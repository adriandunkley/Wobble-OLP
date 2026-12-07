"""Build one clean, nightly-binned file per star from the HARPS RVBank (ver. 02) archive.

Usage: python prep.py
Writes data/stars/<target>.npz and data/star_table.csv (metadata only: no velocity is printed).
"""
import os

import numpy as np
import pandas as pd

import config as C


def mad_sigma(x):
    med = np.nanmedian(x)
    return 1.4826 * np.nanmedian(np.abs(x - med))


def clip_mask(x, nsig):
    """True where x is within nsig robust sigmas of its median (NaN counts as outside)."""
    s = mad_sigma(x)
    if not np.isfinite(s) or s == 0:
        return np.isfinite(x)
    return np.abs(x - np.nanmedian(x)) <= nsig * s


def prepare_star(df):
    """df: all archive rows of one target. Returns dict of arrays or None if too few nights remain."""
    df = df[(df["f_RV"] == 0) & np.isfinite(df[C.RV_COL]) & np.isfinite(df[C.ERV_COL])]
    df = df[(df[C.ERV_COL] > 0) & (df[C.ERV_COL] < C.MAX_RV_ERR)].copy()
    if len(df) < C.MIN_NIGHTS:
        return None
    df["era"] = (df["BJD"] >= C.FIBRE_UPGRADE_BJD).astype(int)
    # clip velocities within each era (offsets differ between eras)
    keep = np.zeros(len(df), bool)
    for e in (0, 1):
        m = (df["era"] == e).values
        if m.sum() >= 5:
            keep[m] = clip_mask(df[C.RV_COL].values[m], C.CLIP_SIGMA)
        else:
            keep[m] = True
    df = df[keep].copy()
    # indicators: outliers become missing, per era
    for name in C.INDICATORS + C.OBS_COVARIATES:
        v = df[name].astype(float).values.copy()
        for e in (0, 1):
            m = (df["era"] == e).values
            if m.sum() >= 5:
                bad = ~clip_mask(v[m], C.CLIP_SIGMA)
                vm = v[m]
                vm[bad] = np.nan
                v[m] = vm
        df[name] = v
    # nightly bins (HARPS is in Chile: the night never straddles the integer BJD - 0.2 boundary by much)
    df["night"] = np.floor(df["BJD"] - 0.2).astype(int)
    w = 1.0 / df[C.ERV_COL].values ** 2
    df["w"] = w
    g = df.groupby("night")
    wsum = g["w"].sum()
    t = (df["BJD"] * df["w"]).groupby(df["night"]).sum() / wsum
    rv = (df[C.RV_COL] * df["w"]).groupby(df["night"]).sum() / wsum
    erv = np.sqrt(1.0 / wsum)
    era = g["era"].max()
    ind = {}
    for name in C.INDICATORS + C.OBS_COVARIATES:
        ok = np.isfinite(df[name].values)
        num = (df[name].where(ok, 0.0) * df["w"].where(ok, 0.0)).groupby(df["night"]).sum()
        den = df["w"].where(ok, 0.0).groupby(df["night"]).sum()
        ind[name] = (num / den.where(den > 0)).values
    t, rv, erv, era = t.values, rv.values, erv.values, era.values
    if len(t) < C.MIN_NIGHTS:
        return None
    names, cols, miss = [], [], []
    for name in C.INDICATORS + C.OBS_COVARIATES:
        v = ind[name]
        frac = np.mean(~np.isfinite(v))
        if frac > C.MAX_MISSING_FRAC:
            continue
        # centre per era (the fibre change shifts line-shape indicators), fill gaps with zero, scale robustly
        z = v.copy()
        for e in (0, 1):
            m = era == e
            if m.any() and np.isfinite(z[m]).any():
                z[m] = z[m] - np.nanmedian(z[m])
        s = mad_sigma(z)
        if not np.isfinite(s) or s == 0:
            continue
        z = np.where(np.isfinite(z), z / s, 0.0)
        names.append(name)
        cols.append(z)
        miss.append(frac)
    is_act = np.array([n in C.INDICATORS for n in names])
    if is_act.sum() < 3:
        return None
    return dict(t=t, rv=rv, erv=erv, era=era, Z=np.column_stack(cols), znames=np.array(names),
                zmiss=np.array(miss), is_activity=is_act)


def main():
    os.makedirs(C.STARS, exist_ok=True)
    cols = ["target", "BJD", C.RV_COL, C.ERV_COL, "f_RV"] + C.INDICATORS + C.OBS_COVARIATES
    df = pd.read_csv(os.path.join(C.RAW, "HARPS_RVBank_ver02.csv"), usecols=cols, low_memory=False)
    nights = df.assign(n=np.floor(df["BJD"] - 0.2)).groupby("target")["n"].nunique()
    rows = []
    for target in nights[nights >= C.MIN_NIGHTS_RAW].index:
        out = prepare_star(df[df["target"] == target])
        if out is None:
            rows.append(dict(target=target, kept=False))
            continue
        np.savez(os.path.join(C.STARS, target + ".npz"), **out)
        rows.append(dict(target=target, kept=True, nights=len(out["t"]), span=np.ptp(out["t"]),
                         n_pre=int((out["era"] == 0).sum()), n_post=int((out["era"] == 1).sum()),
                         n_ind=len(out["znames"]), indicators=" ".join(out["znames"]),
                         median_err=float(np.median(out["erv"])), dev=C.is_dev(target)))
    tab = pd.DataFrame(rows)
    tab.to_csv(os.path.join(C.ROOT, "data", "star_table.csv"), index=False)
    k = tab[tab.kept]
    print("targets with >= %d raw nights: %d; kept: %d; development: %d; test: %d"
          % (C.MIN_NIGHTS_RAW, len(tab), len(k), int(k.dev.sum()), int((~k.dev.astype(bool)).sum())))


if __name__ == "__main__":
    main()
