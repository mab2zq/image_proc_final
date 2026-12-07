## Final project

import os, sys, csv
import numpy as np
import skimage as ski
from scipy import ndimage as ndi, signal
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

here = os.path.dirname(os.path.abspath(__file__))
figdir = os.path.join(here, "..", "figures")
path = sys.argv[1] if len(sys.argv) > 1 else "stock_Duelmen_Boernste_cornfield_0091_w3000.jpg"
ROW_SPACING_M = 0.75    
MIN_GAP_M = 0.30      

rgb = ski.transform.rescale(ski.util.img_as_float(ski.io.imread(path))[..., :3], 0.5, channel_axis=2, anti_aliasing=True)
s = rgb.sum(axis=2) + 1e-6
exg = ski.filters.gaussian((2 * rgb[..., 1] - rgb[..., 0] - rgb[..., 2]) / s, sigma=1.5)
t = ski.filters.threshold_otsu(exg)
mask = ski.morphology.remove_small_objects(exg > t, max_size=99)

def period(profile, lo=3):
    p = profile - profile.mean(); sp = np.abs(np.fft.rfft(p)); f = np.fft.rfftfreq(p.size)
    k = np.argmax(sp[lo:]) + lo
    return 1 / f[k], sp[k] / sp[lo:].mean()
## row direction: the profile across the rows is strongly periodic
pc, sc = period(mask.mean(axis=0)); pr, sr = period(mask.mean(axis=1))
horizontal = sr > sc
if horizontal:                       ## work with rows running vertically
    mask, exg, rgb_w = mask.T, exg.T, np.transpose(rgb, (1, 0, 2))
else:
    rgb_w = rgb
spacing = pr if horizontal else pc
m_per_px = ROW_SPACING_M / spacing
prof = ndi.gaussian_filter1d(mask.mean(axis=0), 5)
rows, _ = signal.find_peaks(prof, distance=0.7 * spacing, prominence=0.2 * prof.max())
print(f"image {rgb.shape[1]}x{rgb.shape[0]} px (half resolution); rows run {'horizontally' if horizontal else 'vertically'}; "
      f"row spacing {spacing:.0f} px -> {m_per_px*1000:.1f} mm/px (if rows are {ROW_SPACING_M} m); Otsu threshold ExG > {t:.3f}")

per_row = []
half = int(0.5 * spacing)
for x in rows:
    band = mask[:, max(0, x - half):x + half]
    if band.shape[1] < 2 * half:     ## skip rows cut by the image edge
        continue
    along = band.any(axis=1)
    along = ndi.binary_closing(along, np.ones(max(1, int(0.03 / m_per_px))))
    runs, _ = ndi.label(~along)
    gaps = np.bincount(runs.ravel())[1:] * m_per_px
    skips = gaps[gaps >= MIN_GAP_M]
    width = band.sum(axis=1) * m_per_px                      ## canopy width at each position
    ## in-row plant spacing: plants alternate leaves along the row; the green signal along the
    ## row repeats with the plant spacing -> autocorrelation peak between 8 and 40 cm
    g = exg[:, x - half // 2:x + half // 2].mean(axis=1); g = g - g.mean()
    ac = np.correlate(g, g, "full")[g.size - 1:]; ac /= ac[0]
    lo, hi = int(0.08 / m_per_px), int(0.40 / m_per_px)
    pk, pr_ = signal.find_peaks(ac[lo:hi], prominence=0.05)   ## require a genuine local peak
    if pk.size:
        k = lo + int(pk[np.argmax(pr_["prominences"])]); plant_sp = k * m_per_px
    else:
        k = lo; plant_sp = np.nan                             ## no repeat distance found
    per_row.append(dict(row_pos_px=int(x), cover_pct=100 * band.mean(), canopy_width_m=float(np.median(width)),
                        occupied_pct=100 * along.mean(), skips=int(skips.size),
                        plant_spacing_m=plant_sp, spacing_acf=float(ac[k]),
                        row_length_m=mask.shape[0] * m_per_px))
occ = np.array([r["occupied_pct"] for r in per_row]); cw = np.array([r["canopy_width_m"] for r in per_row])
ps = np.array([r["plant_spacing_m"] for r in per_row])
with open(os.path.join(here, "..", "per_row.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(per_row[0])); w.writeheader(); w.writerows(per_row)
for i, r in enumerate(per_row):
    print(f"  row {i+1}: cover {r['cover_pct']:.0f}% of band, canopy width {r['canopy_width_m']:.2f} m, "
          f"occupied {r['occupied_pct']:.0f}%, skips {r['skips']}, plant spacing " + (f"{r['plant_spacing_m']*100:.0f} cm" if np.isfinite(r['plant_spacing_m']) else "not found"))
n_sp = int(np.isfinite(ps).sum())
pop = 10000 / (ROW_SPACING_M * np.nanmedian(ps)) if n_sp >= len(ps) / 2 else np.nan
print(f"{len(per_row)} complete rows; field cover {100*mask.mean():.0f}%; canopy width {cw.mean():.2f} m (CV {cw.std()/cw.mean()*100:.0f}%); "
      f"row occupancy {occ.mean():.0f}% (CV {occ.std()/occ.mean()*100:.0f}%); "
      f"skips >= {MIN_GAP_M} m: {sum(r['skips'] for r in per_row)} in {sum(r['row_length_m'] for r in per_row):.0f} m of row; "
      + (f"median plant spacing {np.nanmedian(ps)*100:.0f} cm -> about {pop:,.0f} plants/ha" if np.isfinite(pop)
       else f"plant spacing: no reliable repeat distance (found in {n_sp} of {len(ps)} rows) -> plant density not estimated"))
with open(os.path.join(here, "..", "summary.csv"), "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["rows", "row_spacing_px", "m_per_px", "field_cover_pct", "canopy_width_mean_m", "canopy_width_cv_pct",
                                    "occupied_mean_pct", "skips_total", "row_length_total_m", "plant_spacing_median_m", "plants_per_ha"])
    w.writerow([len(per_row), round(spacing, 1), round(m_per_px, 5), round(100 * mask.mean(), 1), round(cw.mean(), 3),
                round(cw.std() / cw.mean() * 100, 1), round(occ.mean(), 1), sum(r["skips"] for r in per_row),
                round(sum(r["row_length_m"] for r in per_row), 1), (round(float(np.nanmedian(ps)), 3) if n_sp else ""), (round(pop) if np.isfinite(pop) else "")])

fig, ax = plt.subplots(1, 3, figsize=(18, 6), gridspec_kw={"width_ratios": [1.2, 1.2, 1]})
ax[0].imshow(rgb); ax[0].set_title("stock image (half resolution)")
ov = rgb.copy(); mk = mask.T if horizontal else mask; ov[mk] = [1, 0, 1]
ax[1].imshow(ov)
for x in [r["row_pos_px"] for r in per_row]:
    (ax[1].axhline if horizontal else ax[1].axvline)(x, color="yellow", lw=0.8)
ax[1].set_title(f"canopy (magenta) and {len(per_row)} detected rows (yellow)")
ax[2].bar(np.arange(1, len(per_row) + 1) - 0.2, cw, width=0.4, color="seagreen", label="canopy width (m)")
ax[2].set_xlabel("row (top to bottom)"); ax[2].set_ylabel("median green canopy width (m)")
ax[2].set_title(f"canopy width per row (CV {cw.std()/cw.mean()*100:.0f}%)")
for a in ax[:2]: a.axis("off")
plt.tight_layout(); plt.savefig(os.path.join(figdir, "cornfield_stand_map.png"), dpi=70)

## along-row signal and its autocorrelation for one row (illustration of the spacing estimate)
x = per_row[len(per_row) // 2]["row_pos_px"]
g = exg[:, x - half // 2:x + half // 2].mean(axis=1); g = g - g.mean()
ac = np.correlate(g, g, "full")[g.size - 1:]; ac /= ac[0]
fig, ax = plt.subplots(1, 2, figsize=(14, 3.5))
ax[0].plot(np.arange(g.size) * m_per_px, g); ax[0].set_xlabel("position along row (m)"); ax[0].set_ylabel("green index (centred)")
ax[0].set_title("green signal along a middle row")
lag = np.arange(ac.size) * m_per_px * 100
ax[1].plot(lag[:int(1.0 / m_per_px)], ac[:int(1.0 / m_per_px)]); ax[1].set_xlabel("shift (cm)"); ax[1].set_ylabel("autocorrelation")
ax[1].axvspan(8, 40, color="orange", alpha=0.15, label="plausible plant spacing")
ax[1].legend(); ax[1].set_title("no clear repeat distance: overlapping leaves hide single plants")
plt.tight_layout(); plt.savefig(os.path.join(figdir, "plant_spacing_autocorrelation.png"), dpi=80)
