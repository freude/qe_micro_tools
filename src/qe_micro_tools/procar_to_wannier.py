#!/usr/bin/env python3
"""
wannier_projections.py
======================
Suggest `num_wann` and a `projections` block for Wannier90 from a VASP
POSCAR, a (lm-decomposed) PROCAR, and a frozen (inner) energy window.

Method
------
1. For every k-point, find the bands whose energy lies inside the frozen
   window [emin, emax] (+ optional Fermi-energy shift).
2. Sum the orbital projections (from the PROCAR) of those bands, average over
   k-points, and (optionally) renormalise each band so that its projections
   sum to one.  The result is "how many bands' worth" of each atom/orbital
   character lives inside the window.
3. Divide by the capacity of the shell/orbital (2l+1, x2 for spinors) to get
   an occupancy ratio.  Shells (or orbitals) with ratio >= --threshold are
   selected as projections.
4. num_wann = number of selected orbitals (x number of atoms, x2 for SOC).
   Wannier90 requires num_wann >= max number of bands inside the frozen window
   at any k-point; if the selection is smaller, the best remaining
   shells/orbitals are added until this holds.

Usage
-----
  python wannier_projections.py POSCAR PROCAR EMIN EMAX [options]

  # window of -2 .. +3 eV relative to E_F = 5.4321 eV
  python wannier_projections.py POSCAR PROCAR -2 3 --efermi 5.4321

Everything except the final .win-style block is printed as Wannier90 comments
(lines starting with "!"), so the whole output can be pasted into a .win file.

Notes
-----
* PROCAR energies are absolute, so give --efermi if EMIN/EMAX are relative.
* Requires a PROCAR written with LORBIT = 11 or 12.
* Spin-polarised (ISPIN=2) PROCARs: choose the channel with --spin.
* Non-collinear/SOC PROCARs are auto-detected (or force with --soc).
"""

import argparse
import re
import sys

import numpy as np

# --------------------------------------------------------------------------
# Orbital bookkeeping
# --------------------------------------------------------------------------
# VASP lm-decomposed column names -> (l, Wannier90 name)
ORBITALS = {
    "s": (0, "s"),
    "py": (1, "py"), "pz": (1, "pz"), "px": (1, "px"),
    "dxy": (2, "dxy"), "dyz": (2, "dyz"), "dz2": (2, "dz2"),
    "dxz": (2, "dxz"), "x2-y2": (2, "dx2-y2"), "dx2": (2, "dx2-y2"),
    "fy3x2": (3, "fy(3x2-y2)"), "fxyz": (3, "fxyz"), "fyz2": (3, "fyz2"),
    "fz3": (3, "fz3"), "fxz2": (3, "fxz2"), "fzx2": (3, "fz(x2-y2)"),
    "fx3": (3, "fx(x2-3y2)"),
}
L_NAME = {0: "s", 1: "p", 2: "d", 3: "f"}


# --------------------------------------------------------------------------
# POSCAR
# --------------------------------------------------------------------------
def read_poscar(path, species_override=None):
    """Return (species_per_atom, fractional_coords[natoms,3])."""
    with open(path) as f:
        lines = [l.rstrip("\n") for l in f]

    scale = float(lines[1].split()[0])
    lat = np.array([[float(x) for x in lines[i].split()[:3]] for i in (2, 3, 4)])
    if scale < 0:  # negative scale = target volume
        scale = (-scale / abs(np.linalg.det(lat))) ** (1.0 / 3.0)
    lat = lat * scale

    tok = lines[5].split()
    if all(re.match(r"[A-Za-z]", t) for t in tok):  # VASP 5 format
        names = [re.match(r"[A-Za-z]+", t).group(0) for t in tok]
        counts = [int(x) for x in lines[6].split()]
        idx = 7
    else:  # VASP 4 format: no element line
        counts = [int(x) for x in tok]
        idx = 6
        names = species_override
        if names is None:
            guess = [re.match(r"[A-Za-z]+", t) for t in lines[0].split()]
            guess = [g.group(0) for g in guess if g]
            names = guess if len(guess) == len(counts) else None
        if names is None:
            print("! WARNING: POSCAR has no element names; using X1, X2, ... "
                  "(use --species to set them)", file=sys.stderr)
            names = [f"X{i + 1}" for i in range(len(counts))]
    if len(names) != len(counts):
        sys.exit("ERROR: number of species names does not match POSCAR counts")

    if lines[idx].strip().lower().startswith("s"):  # Selective dynamics
        idx += 1
    cartesian = lines[idx].strip().lower()[0] in "ck"
    idx += 1

    nat = sum(counts)
    xyz = np.array([[float(x) for x in lines[idx + i].split()[:3]] for i in range(nat)])
    frac = xyz * scale @ np.linalg.inv(lat) if cartesian else xyz

    atom_species = []
    for n, c in zip(names, counts):
        atom_species += [n] * c
    return atom_species, frac


# --------------------------------------------------------------------------
# PROCAR
# --------------------------------------------------------------------------
HDR_RE = re.compile(r"#\s*of\s*k-points:\s*(\d+)\s*#\s*of\s*bands:\s*(\d+)\s*#\s*of\s*ions:\s*(\d+)")
BAND_RE = re.compile(r"^band\s+(\d+)\s*#\s*energy\s*(-?\d+\.?\d*(?:[eE][-+]?\d+)?)")


class ProcarReader:
    """Streams a PROCAR, keeping only bands inside [emin, emax]."""

    def __init__(self, path, emin, emax, spin, normalize):
        self.path, self.emin, self.emax = path, emin, emax
        self.target_spin, self.normalize = spin, normalize
        self.nk = self.nb = self.ni = 0
        self.orbs = None
        self.W = self.Wk = self.nin = None
        self.first_nhdr = None
        self.cur = None
        self.kidx = -1

    def _finish_band(self):
        c = self.cur
        self.cur = None
        if c is None:
            return
        if self.first_nhdr is None:
            self.first_nhdr = c["nhdr"]
        if c["active"] and c["nrows"] == self.ni:
            P = c["rows"]
            if self.normalize:
                t = P.sum()
                P = P / t if t > 1e-8 else np.zeros_like(P)
            self.W += P
            self.Wk[self.kidx] += P
            self.nin[self.kidx] += 1

    def _alloc(self, norb):
        self.W = np.zeros((self.ni, norb))
        self.Wk = np.zeros((self.nk, self.ni, norb))

    def run(self):
        spin = -1
        with open(self.path) as f:
            for line in f:
                s = line.strip()
                if not s:
                    continue

                if s.startswith("#"):
                    m = HDR_RE.search(s)
                    if m:
                        self._finish_band()
                        spin += 1
                        if spin > self.target_spin:
                            break
                        self.nk, self.nb, self.ni = map(int, m.groups())
                        self.kidx = -1
                        if self.nin is None:
                            self.nin = np.zeros(self.nk, dtype=int)
                    continue
                if spin != self.target_spin:
                    continue

                if s.startswith("k-point"):
                    self._finish_band()
                    self.kidx += 1
                    continue

                m = BAND_RE.match(s)
                if m:
                    self._finish_band()
                    e = float(m.group(2))
                    active = self.emin <= e <= self.emax
                    self.cur = dict(E=e, active=active, nhdr=0, nrows=0, rows=None)
                    continue

                if self.cur is None:
                    continue
                c = self.cur
                tok = s.split()

                if tok[0] == "ion":  # header of a projection block
                    c["nhdr"] += 1
                    if c["nhdr"] == 1:
                        names = [t.lower() for t in tok[1:]]
                        if names and names[-1] == "tot":
                            names = names[:-1]
                        if self.orbs is None:
                            self.orbs = names
                            self._alloc(len(names))
                        if c["active"]:
                            c["rows"] = np.zeros((self.ni, len(self.orbs)))
                elif (c["nhdr"] == 1 and c["active"] and tok[0].isdigit()
                      and c["nrows"] < self.ni):
                    vals = [float(x) for x in tok[1:1 + len(self.orbs)]]
                    c["rows"][int(tok[0]) - 1, :] = vals
                    c["nrows"] += 1
            self._finish_band()

        if self.orbs is None:
            sys.exit(f"ERROR: could not read spin channel {self.target_spin} "
                     "from PROCAR (LORBIT=11/12 required)")
        return self


# --------------------------------------------------------------------------
# Analysis
# --------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(
        description="Suggest num_wann and projections for Wannier90 from POSCAR, "
                    "PROCAR and a frozen energy window.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("poscar", help="POSCAR (or CONTCAR) file")
    ap.add_argument("procar", help="lm-decomposed PROCAR file")
    ap.add_argument("emin", type=float, help="lower edge of frozen window (eV)")
    ap.add_argument("emax", type=float, help="upper edge of frozen window (eV)")
    ap.add_argument("--efermi", type=float, default=0.0,
                    help="Fermi energy added to EMIN/EMAX (window given relative to E_F)")
    ap.add_argument("--format", type=int, default=0,
                    help="If 1 prints only num_wann")
    ap.add_argument("--threshold", type=float, default=0.25,
                    help="min occupancy ratio (weight / capacity) to select a shell/orbital")
    ap.add_argument("--mode", choices=["auto", "shell", "orbital"], default="auto",
                    help="auto: judge each orbital (pz, dxz, ...) and write the whole "
                         "shell (p, d) only when ALL its m-components pass the threshold; "
                         "shell: judge whole l-shells only; "
                         "orbital: always list individual orbitals")
    ap.add_argument("--include", nargs="+", metavar="SPECIES:SHELL",
                    help="force projections regardless of threshold, e.g. "
                         "--include S:p  (in --mode orbital use names like Mo:dz2)")
    ap.add_argument("--site-specific", action="store_true",
                    help="decide per atom and write f=x,y,z: projections "
                         "instead of per species")
    ap.add_argument("--spin", choices=["up", "down"], default="up",
                    help="spin channel for ISPIN=2 PROCARs")
    ap.add_argument("--soc", action="store_true",
                    help="force spinor treatment (normally auto-detected)")
    ap.add_argument("--no-normalize", action="store_true",
                    help="use raw PROCAR weights instead of renormalising each band")
    ap.add_argument("--species", nargs="+",
                    help="element names for VASP-4 style POSCAR without element line")

    args = ap.parse_args()

    flag = args.format

    elo, ehi = args.emin + args.efermi, args.emax + args.efermi
    if elo >= ehi:
        sys.exit("ERROR: EMIN must be smaller than EMAX")

    atom_species, frac = read_poscar(args.poscar, args.species)
    natoms = len(atom_species)

    pr = ProcarReader(args.procar, elo, ehi, 0 if args.spin == "up" else 1,
                      not args.no_normalize).run()
    if pr.ni != natoms:
        sys.exit(f"ERROR: PROCAR has {pr.ni} ions but POSCAR has {natoms} atoms")
    for o in pr.orbs:
        if o not in ORBITALS:
            sys.exit(f"ERROR: unrecognised PROCAR orbital column '{o}'")

    soc = args.soc or (pr.first_nhdr is not None and pr.first_nhdr >= 4)
    nsp = 2 if soc else 1
    nmax, nmin = int(pr.nin.max()), int(pr.nin.min())
    if nmax == 0:
        sys.exit("ERROR: no bands inside the frozen window")

    orb_l = [ORBITALS[o][0] for o in pr.orbs]
    orb_w90 = [ORBITALS[o][1] for o in pr.orbs]
    norb = len(pr.orbs)
    wavg = pr.W / pr.nk  # band-equivalents per k, [ion, orb]

    # ---- sites: per species (default) or per atom -------------------------
    site_specific = args.site_specific
    order = list(dict.fromkeys(atom_species))
    if not site_specific:
        # same name in separate POSCAR species blocks would be ambiguous
        blocks = [a for i, a in enumerate(atom_species)
                  if i == 0 or a != atom_species[i - 1]]
        if len(blocks) != len(order):
            print("! NOTE: same element appears in several POSCAR blocks -> "
                  "switching to --site-specific")
            site_specific = True
    if site_specific:
        sites = [([i], atom_species[i]) for i in range(natoms)]
    else:
        sites = [([i for i, a in enumerate(atom_species) if a == sp], sp)
                 for sp in order]

    # ---- candidate units (shell or orbital per site) ------------------------
    units = []
    for si, (atoms, name) in enumerate(sites):
        w = wavg[atoms].mean(axis=0)
        if args.mode == "shell":
            for l in sorted(set(orb_l)):
                cols = [j for j in range(norb) if orb_l[j] == l]
                wt = w[cols].sum()
                units.append(dict(site=si, cols=cols, label=L_NAME[l], weight=wt,
                                  ratio=wt / (len(cols) * nsp), l=l,
                                  size=len(cols) * len(atoms) * nsp))
        else:  # "orbital" and "auto": judge every orbital separately
            for j in range(norb):
                units.append(dict(site=si, cols=[j], label=orb_w90[j], weight=w[j],
                                  ratio=w[j] / nsp, l=orb_l[j],
                                  size=len(atoms) * nsp))
    inc = {s.lower() for s in (args.include or [])}
    def keys_of(u):
        name = sites[u["site"]][1]
        ks = {f"{name}:{u['label']}".lower()}
        if args.mode == "auto":  # a whole shell can be forced as well, e.g. S:p
            ks.add(f"{name}:{L_NAME[u['l']]}".lower())
        return ks
    known = set().union(*(keys_of(u) for u in units))
    for s in sorted(inc - known):
        print(f"! WARNING: --include {s} matches nothing (check species/shell name)",
              file=sys.stderr)
    for u in units:
        u["forced"] = bool(keys_of(u) & inc)
        u["sel"] = u["ratio"] >= args.threshold or u["forced"]
        u["added"] = False

    num_wann = sum(u["size"] for u in units if u["sel"])
    if num_wann < nmax:
        for u in sorted((u for u in units if not u["sel"]),
                        key=lambda u: -u["ratio"]):
            if num_wann >= nmax:
                break
            if u["ratio"] <= 0:
                break
            u["sel"] = u["added"] = True
            num_wann += u["size"]

    # ---- coverage of the selection ---------------------------------------------
    sel_k = np.zeros(pr.nk)
    for u in units:
        if u["sel"]:
            atoms = sites[u["site"]][0]
            sel_k += pr.Wk[:, atoms, :][:, :, u["cols"]].sum(axis=(1, 2))
    tot_k = pr.Wk.sum(axis=(1, 2))
    ok = (pr.nin > 0) & (tot_k > 1e-8)
    cover = sel_k[ok] / tot_k[ok] if ok.any() else np.array([0.0])

    # ---- report (as Wannier90 comments) ------------------------------------------
    p = lambda s="": print(s)

    if flag == 1:
        p(f"NUM_WANN = {num_wann}")
    else:
        p("! ---------------------------------------------------------------")
        p("! Suggested Wannier90 setup (wannier_projections.py)")
        p(f"! Frozen window : {elo:.4f} .. {ehi:.4f} eV  (EMIN/EMAX = "
          f"{args.emin} .. {args.emax}, E_F shift = {args.efermi})")
        p(f"! k-points      : {pr.nk}   spin channel: "
          f"{'spinor (SOC)' if soc else args.spin}   mode: {args.mode}"
          f"{'  (site-specific)' if site_specific else ''}")
        p(f"! Bands in frozen window per k-point: min = {nmin}, max = {nmax}")
        p(f"! Occupancy threshold: {args.threshold}   "
          f"weights {'renormalised per band' if not args.no_normalize else 'raw'}")
        p("!")
        p("! Character inside the window (band-equivalents per k, per atom; ratio = weight/capacity)")
        for si, (atoms, name) in enumerate(sites):
            tag = (f"{name} (atom {atoms[0] + 1})" if site_specific
                   else f"{name} (x{len(atoms)})")
            cells = []
            for u in (u for u in units if u["site"] == si):
                mark = "*" if u["sel"] else " "
                cells.append(f"{u['label']}:{u['weight']:.2f}/{u['ratio']:.2f}{mark}")
            p(f"!   {tag:<18s} " + "  ".join(cells))
        p("!   (* = selected)")
        near = [u for u in units if not u["sel"] and u["ratio"] >= 0.03]
        if near:
            p("! Below threshold but non-negligible: "
              + ", ".join(f"{sites[u['site']][1]}:{u['label']} ({u['ratio']:.2f})"
                          for u in near))
            p("!   -> lower --threshold or use --include (e.g. --include "
              f"{sites[near[0]['site']][1]}:{near[0]['label']}) to add them")
        forced = [u for u in units if u["forced"] and u["ratio"] < args.threshold]
        if forced:
            p("! Forced by --include: "
              + ", ".join(f"{sites[u['site']][1]}:{u['label']}" for u in forced))
        added = [u for u in units if u["added"]]
        if added:
            p("!")
            p("! NOTE: selection by threshold gave fewer than the max number of bands "
              "in the window;")
            p("!       these were added to reach num_wann >= %d: " % nmax
              + ", ".join(f"{sites[u['site']][1]}:{u['label']}" for u in added))
        p("!")
        p(f"! Selected projections capture {100 * cover.mean():.1f}% of the band "
          f"character in the window on average (min over k: {100 * cover.min():.1f}%)")
        if num_wann > nmax:
            p(f"! num_wann ({num_wann}) > max bands in window ({nmax}): "
              "choose dis_win_min/max so num_bands >= num_wann and the")
            p("! frozen window sits inside the outer window (disentanglement needed).")
        elif num_wann == nmax and nmin == nmax:
            p("! num_wann equals the constant number of bands in the window: "
              "isolated group, no disentanglement needed.")
        p("! ---------------------------------------------------------------")
        p()
        p(f"num_wann       = {num_wann}")
        p(f"dis_froz_min   = {elo:.4f}")
        p(f"dis_froz_max   = {ehi:.4f}")
        if soc:
            p("spinors        = .true.")
        p()
        p("begin projections")
        for si, (atoms, name) in enumerate(sites):
            if args.mode == "auto":
                labs = []
                for l in sorted(set(orb_l)):
                    us = [u for u in units if u["site"] == si and u["l"] == l]
                    sel = [u for u in us if u["sel"]]
                    if not sel:
                        continue
                    labs.append(L_NAME[l] if len(sel) == len(us)
                                else ";".join(u["label"] for u in sel))
            else:
                labs = [u["label"] for u in units if u["site"] == si and u["sel"]]
            if not labs:
                continue
            if site_specific:
                x = frac[atoms[0]]
                site = f"f={x[0]:.8f},{x[1]:.8f},{x[2]:.8f}"
            else:
                site = name
            p(f"{site}:{';'.join(labs)}")
        p("end projections")


if __name__ == "__main__":
    main()