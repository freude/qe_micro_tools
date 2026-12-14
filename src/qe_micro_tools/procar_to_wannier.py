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

  # only Mo atoms, exactly 10 Wannier functions
  python wannier_projections.py POSCAR PROCAR -2 3 --atoms Mo --num-wann 10

  # only the upper half of a slab (fractional c >= 0.5), atoms 1-4 excluded
  python wannier_projections.py POSCAR PROCAR -2 3 --region c 0.5 1 --exclude-atoms 1-4

  # atoms within 3 Angstrom of a defect site
  python wannier_projections.py POSCAR PROCAR -2 3 --sphere 1.2 0.0 20.1 3.0

Selecting a subset of the atoms of a species switches to site-specific
projections (f=x,y,z:...), since a species projection in Wannier90 applies to
every atom of that species.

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
    return atom_species, frac, lat


# --------------------------------------------------------------------------
# Atom selection (species / indices / spatial region)
# --------------------------------------------------------------------------
def parse_atom_selector(tokens, atom_species):
    """Species names and/or 1-based indices/ranges ('Mo', '3', '5-8') -> set of 0-based indices."""
    natoms = len(atom_species)
    lower = [a.lower() for a in atom_species]
    out = set()
    for tok in tokens:
        for t in tok.split(","):
            t = t.strip()
            if not t:
                continue
            m = re.fullmatch(r"(\d+)(?:-(\d+))?", t)
            if m:
                i0 = int(m.group(1))
                i1 = int(m.group(2) or i0)
                if not 1 <= i0 <= i1 <= natoms:
                    sys.exit(f"ERROR: atom range '{t}' outside 1..{natoms}")
                out.update(range(i0 - 1, i1))
            elif t.lower() in lower:
                out.update(i for i, a in enumerate(lower) if a == t.lower())
            else:
                sys.exit(f"ERROR: '{t}' is neither an atom index/range nor a species "
                         f"in the POSCAR ({', '.join(dict.fromkeys(atom_species))})")
    return out


def in_region(frac, lat, regions, spheres):
    """Boolean mask of atoms satisfying ALL --region and --sphere conditions.

    Fractional coordinates are wrapped into [0, 1) first; Cartesian ones are
    computed from the wrapped fractional coordinates.  A fractional range with
    MIN > MAX wraps around the cell boundary (e.g. c 0.9 0.1).
    """
    fw = frac % 1.0
    cart = fw @ lat
    mask = np.ones(len(frac), dtype=bool)
    for axis, lo, hi in regions or []:
        ax = axis.lower()
        if ax in ("a", "b", "c"):
            x = fw[:, "abc".index(ax)]
            mask &= ((x >= lo) & (x <= hi)) if lo <= hi else ((x >= lo) | (x <= hi))
        elif ax in ("x", "y", "z"):
            x = cart[:, "xyz".index(ax)]
            mask &= (x >= lo) & (x <= hi)
        else:
            sys.exit(f"ERROR: --region axis must be one of a,b,c (fractional) or "
                     f"x,y,z (Cartesian, Angstrom), got '{axis}'")
    if spheres:
        shifts = np.array([[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1)
                           for k in (-1, 0, 1)]) @ lat
        for x0, y0, z0, r in spheres:
            d = cart[:, None, :] + shifts[None, :, :] - np.array([x0, y0, z0])
            mask &= np.linalg.norm(d, axis=2).min(axis=1) <= r  # minimum image
    return mask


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
    ap.add_argument("--atoms", nargs="+", metavar="SEL",
                    help="only consider these atoms: species names and/or 1-based "
                         "indices/ranges, e.g. --atoms Mo  or  --atoms 1 3-5  or  --atoms Mo 6")
    ap.add_argument("--exclude-atoms", nargs="+", metavar="SEL",
                    help="never consider these atoms (same syntax as --atoms)")
    ap.add_argument("--region", nargs=3, action="append", metavar=("AXIS", "MIN", "MAX"),
                    help="only consider atoms with MIN <= coord <= MAX; AXIS a/b/c = "
                         "fractional (MIN > MAX wraps around the cell), x/y/z = Cartesian "
                         "Angstrom. Repeatable; all conditions must hold, e.g. "
                         "--region c 0.5 1.0")
    ap.add_argument("--sphere", nargs=4, type=float, action="append",
                    metavar=("X", "Y", "Z", "R"),
                    help="only consider atoms within R Angstrom (minimum image) of the "
                         "Cartesian point X Y Z. Repeatable; combined with --region by AND")
    ap.add_argument("--num-wann", type=int, metavar="N",
                    help="target num_wann: after the threshold selection, add the "
                         "strongest remaining or drop the weakest selected shells/"
                         "orbitals (never --include ones) to get as close to N as possible")
    ap.add_argument("--no-fill", action="store_true",
                    help="do not add shells/orbitals automatically to reach the max "
                         "number of bands in the frozen window (only warn)")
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

    atom_species, frac, lat = read_poscar(args.poscar, args.species)
    natoms = len(atom_species)

    # ---- atoms to consider ------------------------------------------------------
    regions = []
    for axis, lo, hi in args.region or []:
        try:
            regions.append((axis, float(lo), float(hi)))
        except ValueError:
            sys.exit(f"ERROR: --region {axis} {lo} {hi}: MIN and MAX must be numbers")
    allowed = in_region(frac, lat, regions, args.sphere)
    if args.atoms:
        sel = parse_atom_selector(args.atoms, atom_species)
        allowed &= np.isin(np.arange(natoms), list(sel))
    if args.exclude_atoms:
        exc = parse_atom_selector(args.exclude_atoms, atom_species)
        allowed &= ~np.isin(np.arange(natoms), list(exc))
    allowed_idx = [i for i in range(natoms) if allowed[i]]
    restricted = len(allowed_idx) < natoms
    if not allowed_idx:
        sys.exit("ERROR: no atoms left after --atoms/--exclude-atoms/--region/--sphere")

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
    notes = []
    order = list(dict.fromkeys(atom_species[i] for i in allowed_idx))
    if not site_specific:
        # same name in separate POSCAR species blocks would be ambiguous
        blocks = [a for i, a in enumerate(atom_species)
                  if i == 0 or a != atom_species[i - 1]]
        if len(blocks) != len(dict.fromkeys(atom_species)):
            notes.append("same element appears in several POSCAR blocks -> "
                         "switching to --site-specific")
            site_specific = True
    if not site_specific:
        # a species projection applies to ALL atoms of that species in Wannier90
        partial = [sp for sp in order
                   if any(a == sp and not allowed[i] for i, a in enumerate(atom_species))]
        if partial:
            notes.append("only some atoms of " + ", ".join(partial) + " are selected -> "
                         "switching to --site-specific")
            site_specific = True
    if site_specific:
        sites = [([i], atom_species[i]) for i in allowed_idx]
    else:
        sites = [([i for i in allowed_idx if atom_species[i] == sp], sp)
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
        print(f"! WARNING: --include {s} matches nothing (check species/shell name "
              "and the atom selection)", file=sys.stderr)
    for u in units:
        u["forced"] = bool(keys_of(u) & inc)
        u["sel"] = u["ratio"] >= args.threshold or u["forced"]
        u["added"] = False
        u["dropped"] = False

    num_wann = sum(u["size"] for u in units if u["sel"])
    if args.num_wann is not None:
        target = args.num_wann
    elif args.no_fill:
        target = num_wann
    else:
        target = max(num_wann, nmax)
    if num_wann < target:
        for u in sorted((u for u in units if not u["sel"]),
                        key=lambda u: -u["ratio"]):
            if num_wann >= target:
                break
            if u["ratio"] <= 0:
                break
            u["sel"] = u["added"] = True
            num_wann += u["size"]
    elif num_wann > target:
        for u in sorted((u for u in units if u["sel"] and not u["forced"]),
                        key=lambda u: u["ratio"]):
            if num_wann - u["size"] >= target:
                u["sel"], u["dropped"] = False, True
                num_wann -= u["size"]
            if num_wann == target:
                break

    # ---- coverage of the selection ---------------------------------------------
    sel_k = np.zeros(pr.nk)
    for u in units:
        if u["sel"]:
            atoms = sites[u["site"]][0]
            sel_k += pr.Wk[:, atoms, :][:, :, u["cols"]].sum(axis=(1, 2))
    tot_k = pr.Wk.sum(axis=(1, 2))
    ok = (pr.nin > 0) & (tot_k > 1e-8)
    cover = sel_k[ok] / tot_k[ok] if ok.any() else np.array([0.0])
    on_allowed = (pr.Wk[:, allowed_idx, :].sum(axis=(1, 2))[ok] / tot_k[ok]
                  if ok.any() else np.array([0.0]))

    # ---- report (as Wannier90 comments) ------------------------------------------
    p = lambda s="": print(s)
    def unit_name(u):
        atoms, name = sites[u["site"]]
        return f"{name}{atoms[0] + 1 if site_specific else ''}:{u['label']}"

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
        if restricted:
            p(f"! Atoms considered: {len(allowed_idx)} of {natoms} -> "
              + ", ".join(f"{atom_species[i]}{i + 1}" for i in allowed_idx))
            p(f"!   they carry {100 * on_allowed.mean():.1f}% of the band character in "
              f"the window on average (min over k: {100 * on_allowed.min():.1f}%)")
        for n in notes:
            p(f"! NOTE: {n}")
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
              + ", ".join(f"{unit_name(u)} ({u['ratio']:.2f})"
                          for u in near))
            p("!   -> lower --threshold or use --include (e.g. --include "
              f"{sites[near[0]['site']][1]}:{near[0]['label']}) to add them")
        forced = [u for u in units if u["forced"] and u["ratio"] < args.threshold]
        if forced:
            p("! Forced by --include: "
              + ", ".join(f"{unit_name(u)}" for u in forced))
        added = [u for u in units if u["added"]]
        if added:
            p("!")
            p("! NOTE: selection by threshold gave fewer than the %s;"
              % ("requested --num-wann" if args.num_wann is not None
                 else "max number of bands in the window"))
            p("!       these were added to reach num_wann >= %d: " % target
              + ", ".join(f"{unit_name(u)}" for u in added))
        dropped = [u for u in units if u["dropped"]]
        if dropped:
            p("!")
            p("! NOTE: these passed the threshold but were dropped to meet "
              f"--num-wann {target}: "
              + ", ".join(f"{unit_name(u)}" for u in dropped))
        if args.num_wann is not None and num_wann != target:
            p(f"! WARNING: could not hit --num-wann {target} exactly "
              f"(shell/orbital sizes, --include or no character left); got {num_wann}")
        if num_wann < nmax:
            p(f"! WARNING: num_wann ({num_wann}) < max bands in the frozen window "
              f"({nmax}); Wannier90 will refuse this.")
            p("!          Narrow EMIN/EMAX, widen the atom selection or raise --num-wann.")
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