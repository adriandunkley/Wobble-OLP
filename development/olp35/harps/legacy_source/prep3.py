"""Round 4: build the third pool, stars that no earlier round opened (40 to 59 raw nights, at least 35 kept).

Round 1 used targets with at least 100 raw nights. This pool takes targets with 60 to 99 raw nights and keeps those
with at least 50 nights after the same cuts. Files go to data/stars2/. Only metadata is printed.
Also cross-matches the pool with the NASA Exoplanet Archive table by sky position (same rule as round 1).
"""
import os

import numpy as np
import pandas as pd

import config as C
import prep

STARS2 = os.path.join(C.ROOT, "data", "stars3")
RAW_MIN, RAW_MAX, KEEP_MIN = 40, 59, 35


def main():
    os.makedirs(STARS2, exist_ok=True)
    cols = ["target", "BJD", "ra", "dec", C.RV_COL, C.ERV_COL, "f_RV"] + C.INDICATORS + C.OBS_COVARIATES
    df = pd.read_csv(os.path.join(C.RAW, "HARPS_RVBank_ver02.csv"), usecols=cols, low_memory=False)
    nights = df.assign(n=np.floor(df["BJD"] - 0.2)).groupby("target")["n"].nunique()
    pool = nights[(nights >= RAW_MIN) & (nights <= RAW_MAX)].index
    C.MIN_NIGHTS = KEEP_MIN                      # in memory only; the hashed config file is not touched
    nea = pd.read_csv(os.path.join(C.RAW, "nea_pscomppars.csv"))
    hosts = nea.groupby("hostname").agg(ra=("ra", "first"), dec=("dec", "first"), rotp=("st_rotp", "first"), npl=("pl_name", "size"))
    d2r = np.pi / 180
    rows, xm = [], []
    for target in pool:
        sub = df[df["target"] == target]
        out = prep.prepare_star(sub)
        if out is None:
            rows.append(dict(target=target, kept=False))
            continue
        np.savez(os.path.join(STARS2, target + ".npz"), **out)
        rows.append(dict(target=target, kept=True, nights=len(out["t"]), span=np.ptp(out["t"]), n_ind=len(out["znames"]),
                         indicators=" ".join(out["znames"]), median_err=float(np.median(out["erv"]))))
        ra, dec = sub["ra"].median(), sub["dec"].median()
        cosd = np.clip(np.sin(dec * d2r) * np.sin(hosts.dec.values * d2r) + np.cos(dec * d2r) * np.cos(hosts.dec.values * d2r) * np.cos((ra - hosts.ra.values) * d2r), -1, 1)
        sep = np.degrees(np.arccos(cosd)) * 60
        i = int(np.argmin(sep))
        ok = sep[i] < 3
        xm.append(dict(target=target, nights=len(out["t"]), span=round(float(np.ptp(out["t"]))), host=hosts.index[i] if ok else "",
                       sep_arcmin=round(float(sep[i]), 2) if ok else np.nan, npl=int(hosts.npl.iloc[i]) if ok else 0,
                       rotp=hosts.rotp.iloc[i] if ok else np.nan))
    tab = pd.DataFrame(rows)
    tab.to_csv(os.path.join(C.ROOT, "data", "star_table3.csv"), index=False)
    pd.DataFrame(xm).to_csv(os.path.join(C.ROOT, "data", "crossmatch_nea3.csv"), index=False)
    k = tab[tab.kept == True]
    x = pd.DataFrame(xm)
    print("pool targets: %d; kept: %d; median nights %d; hosts: %d; with archive rotation: %d"
          % (len(tab), len(k), k.nights.median(), int((x.host != "").sum()), int(x.rotp.notna().sum())))


if __name__ == "__main__":
    main()
