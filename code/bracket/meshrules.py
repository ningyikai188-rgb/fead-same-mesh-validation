"""meshrules.py - mesh schemes as rules of the design point (t, r). All sizes in mm.
growth = size slope g (element size grows as h + g * distance): g = 0.85 <-> ANSYS 'Fast / 1.85' (default)."""
import math

ORD = {
    "ORD1":       dict(hg=3.0, hf=1.0),
    "ORDhalf":    dict(hg=3.0, hf=0.5),
    "ORDquarter": dict(hg=3.0, hf=0.25),
    "ORD2":       dict(hg=2.0, hf=1.0),
    "ORDauto":    dict(hg=3.0, hf=None, curv_n=12),
    "ORD1_g12":   dict(hg=3.0, hf=1.0, growth=0.2),
    "ORD1_del":   dict(hg=3.0, hf=1.0, alg2d=5),
    "ORD1_half":  dict(hg=3.0, hf=1.0, half=True),
}


def ref2_sizes(t, r, n_arc_min=16, cap=0.25):
    """REF2 rule: global min(t/3, 1.5); fillet min(pi*r/(2*n_arc_min), cap)  (n_arc_min=16 -> pi*r/32)."""
    return min(t / 3.0, 1.5), min(math.pi * r / (2 * n_arc_min), cap)


def spec(name, t, r, band=None, fil_mult=1.0, glob_mult=1.0, band_mult=1.0, ho="always", node_cap=600000,
         seed=1, n_arc_min=16):
    """band: None, or dict(width_rule='max(r,t/2)', size_rule='hg/2') -> resolved here."""
    if name in ORD:
        s = dict(name=name, growth=0.85, half=False, alg2d=6, alg3d=1, seed=seed, ho=ho, node_cap=node_cap)
        s.update(ORD[name])
        s["hg"] *= glob_mult
        if s.get("hf") is not None:
            s["hf"] = min(s["hf"] * fil_mult, s["hg"])
        return s
    if name == "REF2":
        hg, hf = ref2_sizes(t, r, n_arc_min)
        hg *= glob_mult
        hf = min(hf * fil_mult, hg)
        s = dict(name=name, hg=hg, hf=hf, growth=0.85, half=True, alg2d=6, alg3d=1, seed=seed, ho=ho,
                 node_cap=node_cap, band=None)
        if band:
            w = max(r, t / 2.0)
            hb = (min(t / 3.0, 1.5) / 2.0) * band_mult
            s["band"] = dict(width=w, size=max(hb, hf))
        return s
    raise ValueError(name)
