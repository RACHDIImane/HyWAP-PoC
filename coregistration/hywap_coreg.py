"""
HyWAP co-registration toolbox - PRISMA (PAN + hyperspectral cube) onto Sentinel-2.

Sub-commands
  check   verify the conda environment             python hywap_coreg.py check [--online] [--profile coreg|full]
  fetch   download Sentinel-2 L2A automatically     python hywap_coreg.py fetch --prisma PAN [--date YYYY-MM-DD] [--out s2]
  coreg   measure the PRISMA -> S2 shifts           python hywap_coreg.py coreg --pan PAN --cube HSI --s2 s2 [--apply]
  run     fetch + coreg in one go                   python hywap_coreg.py run --pan PAN --cube HSI [--date YYYY-MM-DD]
  warp    correct a shift varying in the scene      python hywap_coreg.py warp --pan PAN --cube HSI --s2 s2 [--target both|hsi|pan]
  verify  check corrected products against S2   python hywap_coreg.py verify --cube HSI_coreg --pan PAN_coreg --s2 s2
  local   AROSICS local co-registration (optional)  python hywap_coreg.py local --cube HSI --s2 s2 --out HSI_coreg.tif
  Global option: --unsafe-ssl (before the sub-command) for Windows "revocation status unknown" errors.

Typical workflow
  python hywap_coreg.py check --online
  python hywap_coreg.py run --pan PAN --cube HSI --date 2021-03-24     # measure only (dry run)
  -> uniform shift (spread < 0.5 px):  python hywap_coreg.py coreg --pan PAN --cube HSI --s2 s2 --apply
  -> varying shift (spread > 0.5 px):  python hywap_coreg.py warp  --pan PAN --cube HSI --s2 s2 --resampling bilinear

Method (shifts combined in map units, so different resolutions add up)
  A  PAN (5 m) -> S2 visible (B02-B04) on a 10 m working grid       FFT phase correlation, tiled
  B  cube (30 m) -> PAN (pseudo-PAN = mean of cube bands 400-700 nm)
     total cube -> S2 = A + B
  C  checks: cube NIR -> S2 B08, cube SWIR -> S2 B11 (VNIR/SWIR consistency)
  Correction:
   - uniform shift -> translation written into the ENVI header 'map info' (no resampling,
     original header kept as .hdr.orig)
   - varying shift -> shift model (poly1/poly2/poly3/local, simplest adequate one) fitted on the
     tile shifts, cube resampled onto a north-up grid aligned on Sentinel-2 (new file).
"""
import argparse
import importlib
import json
import platform
import re
import shutil
import sys
import tempfile
import warnings
from datetime import date, datetime, timedelta
from pathlib import Path

import numpy as np

# =============================================================================
# 0. NETWORK / SSL SETUP (Windows schannel revocation issue)
# =============================================================================
SCHANNEL_HINT = ("Windows could not check the certificate revocation list (CRL/OCSP servers blocked "
                 "by the network or a proxy). Re-run with --unsafe-ssl: it relaxes certificate "
                 "checks for GDAL image reads only; STAC searches stay verified.")


def configure_ssl(unsafe=False):
    """Point GDAL/curl to the certifi CA bundle (avoids the Windows schannel revocation check
    in most cases). With unsafe=True, also disable GDAL's certificate verification (public
    Sentinel-2 COG reads only)."""
    import os
    if "CURL_CA_BUNDLE" not in os.environ:
        try:
            import certifi
            os.environ["CURL_CA_BUNDLE"] = certifi.where()
        except ImportError:
            pass
    if unsafe:
        os.environ["GDAL_HTTP_UNSAFESSL"] = "YES"
    os.environ.setdefault("GDAL_HTTP_MAX_RETRY", "3")
    os.environ.setdefault("GDAL_HTTP_RETRY_DELAY", "2")


def is_schannel_error(e):
    m = str(e).lower()
    return "schannel" in m or "revocation" in m


# =============================================================================
# 1. ENVIRONMENT CHECK
# =============================================================================
REQUIRED = {
    "geospatial": ["osgeo.gdal", "h5py", "rasterio", "geopandas", "rasterstats", "shapely",
                   "pyproj", "fiona", "pyogrio", "pyarrow"],
    "coregistration": ["arosics", "geoarray", "py_tools_ds"],
    "scientific": ["numpy", "pandas", "scipy", "skimage", "sklearn", "matplotlib", "numba"],
    "stac": ["xarray", "rioxarray", "dask", "odc.stac", "pystac_client", "planetary_computer"],
    "maps / notebook": ["folium", "branca", "mapclassify", "jupyterlab", "ipywidgets", "ipyleaflet"],
    "deep learning": ["torch", "torchvision", "ultralytics", "agribound"],
    "hyperspectral": ["hylite", "spectral"],
}
REQUIRED_COREG = {
    "raster / vector": ["osgeo.gdal", "rasterio", "pyproj", "h5py"],
    "scientific": ["numpy", "pandas", "scipy", "matplotlib"],
    "hyperspectral": ["spectral"],
    "stac": ["xarray", "dask", "odc.stac", "pystac_client", "planetary_computer"],
}
OPTIONAL_COREG = ["arosics"]          # only for the `local` command
MIN_VERSIONS = {"agribound": ((1, 0), None), "ultralytics": ((8, 4, 80), (8, 5)),
                "torch": ((2, 4), None), "shapely": ((2, 1), None), "rasterio": ((1, 4), None)}


def _vt(v):
    out = []
    for p in str(v).split("+")[0].split("."):
        n = "".join(c for c in p if c.isdigit())
        out.append(int(n) if n else 0)
    return tuple(out)


def cmd_check(a):
    res = []

    def rec(sec, name, ok, detail=""):
        res.append((sec, name, {True: "OK", False: "FAIL", None: "WARN"}[ok], detail))

    def run_test(sec, name, fn):
        try:
            rec(sec, name, True, fn() or "")
        except Exception as e:
            rec(sec, name, False, f"{type(e).__name__}: {str(e).splitlines()[0][:90] if str(e) else ''}")

    profile = a.profile
    if profile == "auto":
        profile = "coreg" if "coreg" in Path(sys.prefix).name.lower() else "full"
    print(f"profile: {profile}  ({sys.prefix})")
    required = REQUIRED_COREG if profile == "coreg" else REQUIRED

    rec("python", "python >= 3.11", sys.version_info >= (3, 11),
        f"{platform.python_version()} ({platform.system()} {platform.machine()})")
    rec("python", "conda env 'hywap*'", True if "hywap" in sys.prefix.lower() else None, sys.prefix)

    mods = {}
    if profile == "coreg":
        for n in OPTIONAL_COREG:
            try:
                importlib.import_module(n)
                rec("optional", n, True, "`local` command available")
            except Exception:
                rec("optional", n, None, "not installed - `local` command unavailable (optional)")
    for sec, names in required.items():
        for n in names:
            try:
                m = importlib.import_module(n)
                mods[n] = m
                rec(sec, n, True, str(getattr(m, "__version__", "")))
            except Exception as e:
                rec(sec, n, False, f"{type(e).__name__}: {str(e).splitlines()[0][:80]}")
    for n, (lo, hi) in MIN_VERSIONS.items():
        if n in mods and profile == "full":
            v = _vt(mods[n].__version__)
            rule = f">= {'.'.join(map(str, lo))}" + (f", < {'.'.join(map(str, hi))}" if hi else "")
            rec("versions", f"{n} {rule}", v >= lo and (hi is None or v < hi), mods[n].__version__)

    def t_gdal():
        from osgeo import gdal
        need = ("GTiff", "ENVI") if profile == "coreg" else ("GTiff", "ENVI", "HDF5", "GPKG")
        miss = [d for d in need if gdal.GetDriverByName(d) is None]
        if miss:
            raise RuntimeError(f"missing drivers {miss}"
                               + (" -> conda install -c conda-forge libgdal-hdf5" if "HDF5" in miss else ""))
        return f"GDAL {gdal.__version__}: {' '.join(need)}"

    def t_proj():
        from pyproj import Transformer
        x, y = Transformer.from_crs(4326, 32630, always_xy=True).transform(-4.5, 32.7)
        return f"lon/lat -> UTM30N ({x:.0f}, {y:.0f})"

    def t_io():
        import rasterio
        from rasterio.transform import from_origin
        with tempfile.TemporaryDirectory() as d:
            arr = np.random.rand(3, 40, 40).astype("float32")
            for drv, nm in (("GTiff", "t.tif"), ("ENVI", "t.dat")):
                with rasterio.open(Path(d) / nm, "w", driver=drv, height=40, width=40, count=3,
                                   dtype="float32", crs="EPSG:32630",
                                   transform=from_origin(500000, 3700000, 10, 10)) as w:
                    w.write(arr)
                with rasterio.open(Path(d) / nm) as r:
                    assert np.allclose(r.read(), arr)
        return "GTiff + ENVI round-trip"

    def t_spectral():
        from spectral.io import envi
        with tempfile.TemporaryDirectory() as d:
            h = str(Path(d) / "c.hdr")
            envi.save_image(h, np.zeros((4, 4, 2), "float32"), metadata={"wavelength": [550, 842]})
            assert [float(w) for w in envi.read_envi_header(h)["wavelength"]] == [550, 842]
        return "ENVI wavelengths read"

    def t_torch():
        import torch
        _ = torch.randn(32, 32) @ torch.randn(32, 32)
        return f"CPU OK, CUDA={torch.cuda.is_available()}"

    def t_yolo():
        from ultralytics import YOLO  # noqa: F401
        return "import OK"

    def t_arosics():
        from arosics import COREG  # noqa: F401
        return "import OK"

    tests = [("functional", "GDAL drivers", t_gdal), ("functional", "PROJ", t_proj),
             ("functional", "raster I/O", t_io), ("functional", "spectral ENVI", t_spectral)]
    if profile == "full":
        tests += [("functional", "torch", t_torch), ("functional", "ultralytics YOLO", t_yolo),
                  ("functional", "arosics", t_arosics)]
    for sec, name, fn in tests:
        run_test(sec, name, fn)

    if a.online:
        def t_pc():
            import planetary_computer, pystac_client, rasterio
            cat = pystac_client.Client.open(STAC_URL, modifier=planetary_computer.sign_inplace)
            it = list(cat.search(collections=[COLLECTION], bbox=[-4.6, 32.6, -4.4, 32.8],
                                 datetime="2025-06-01/2025-06-30", max_items=2).items())
            with rasterio.open(it[0].assets["B08"].href) as r:
                r.read(1, window=((0, 32), (0, 32)))
            return f"STAC + COG read OK ({it[0].id})"
        run_test("online", "Planetary Computer S2", t_pc)
        if any(r[1] == "Planetary Computer S2" and r[2] == "FAIL" and is_schannel_error(r[3]) for r in res):
            print("\nNOTE: " + SCHANNEL_HINT)

    w = max(len(r[1]) for r in res)
    cur = None
    print("\nHyWAP environment check\n" + "=" * 78)
    for sec, name, st, det in res:
        if sec != cur:
            print(f"\n-- {sec}"); cur = sec
        print(f"  [{st:^4}] {name:<{w}}  {det}")
    nf = sum(r[2] == "FAIL" for r in res)
    print("\n" + "=" * 78 + f"\n{len(res)} checks, {nf} FAIL" +
          ("" if a.online else "  (add --online to test Sentinel-2 access)"))
    return 1 if nf else 0


# =============================================================================
# 2. SENTINEL-2 AUTOMATIC DOWNLOAD (Microsoft Planetary Computer)
# =============================================================================
STAC_URL = "https://planetarycomputer.microsoft.com/api/stac/v1"
COLLECTION = "sentinel-2-l2a"
SCL_BAD = [0, 1, 3, 8, 9, 10]          # nodata, saturated, shadow, cloud med/high, cirrus
S2_BANDS = ["B02", "B03", "B04", "B08", "B11"]


def prisma_footprint(path):
    import rasterio
    from rasterio.warp import transform_bounds
    with rasterio.open(path) as src:
        if src.crs is None:
            raise ValueError(f"{path} has no CRS - geocode the product first.")
        return src.crs, transform_bounds(src.crs, "EPSG:4326", *src.bounds, densify_pts=21)


def prisma_date(paths, override=None):
    """--date, else YYYYMMDD in a file name, else 'acquisition time' in an ENVI header."""
    if override:
        return datetime.strptime(override, "%Y-%m-%d").date()
    for p in filter(None, paths):
        m = re.search(r"(20\d{2})(\d{2})(\d{2})", Path(p).name)
        if m:
            return date(int(m[1]), int(m[2]), int(m[3]))
        for hdr in (Path(p).with_suffix(".hdr"), Path(str(p) + ".hdr")):
            if hdr.exists():
                m = re.search(r"acquisition time\s*=\s*(\d{4}-\d{2}-\d{2})", hdr.read_text(), re.I)
                if m:
                    return datetime.strptime(m[1], "%Y-%m-%d").date()
    raise ValueError("PRISMA acquisition date not found: pass --date YYYY-MM-DD")


def fetch_s2(prisma, out, d_override=None, days=15, max_cloud=40, bands=None, res=10, date_from=()):
    import odc.stac
    import planetary_computer
    import pystac_client
    import rasterio

    bands = bands or S2_BANDS
    out = Path(out); out.mkdir(parents=True, exist_ok=True)
    crs, bbox = prisma_footprint(prisma)
    d0 = prisma_date([prisma, *date_from], d_override)
    print(f"PRISMA {d0} | {crs.to_string()} | bbox {np.round(bbox, 4).tolist()}")

    cat = pystac_client.Client.open(STAC_URL, modifier=planetary_computer.sign_inplace)
    rng = f"{d0 - timedelta(days=days)}/{d0 + timedelta(days=days)}"
    items = cat.search(collections=[COLLECTION], bbox=bbox, datetime=rng,
                       query={"eo:cloud_cover": {"lt": max_cloud}}).item_collection()
    print(f"{len(items)} S2 L2A tiles in {rng} (tile cloud < {max_cloud}%)")
    if not items:
        raise SystemExit("No scene: widen --days or raise --max-cloud.")

    # rank dates by cloud fraction over the PRISMA footprint (SCL @ 60 m)
    scl = odc.stac.load(items, bands=["SCL"], bbox=bbox, crs=str(crs), resolution=60,
                        groupby="solar_day", chunks={}).SCL.compute()
    rank = []
    for t in scl.time.values:
        v = scl.sel(time=t).values
        valid = v != 0
        if valid.mean() < 0.95:
            continue
        day = np.datetime64(t, "D").astype(object)
        rank.append(dict(date=day, cloud=round(float(np.isin(v[valid], SCL_BAD).mean() * 100), 2),
                         dt=abs((day - d0).days)))
    if not rank:
        raise SystemExit("No date fully covers the PRISMA footprint: widen --days.")
    rank.sort(key=lambda r: (r["cloud"] > 5, r["dt"], r["cloud"]))
    print("Candidates (cloud over PRISMA footprint):")
    for r in rank[:8]:
        print(f"  {r['date']}  cloud {r['cloud']:5.1f}%  |dt| {r['dt']:2d} d")
    best = rank[0]
    print(f"-> selected {best['date']}")

    day_items = [i for i in items if i.datetime.date() == best["date"]]
    ds = odc.stac.load(day_items, bands=bands + ["SCL"], bbox=bbox, crs=str(crs), resolution=res,
                       groupby="solar_day", chunks={},
                       resampling={"SCL": "nearest", "*": "bilinear"}).isel(time=0).compute()
    gb = ds.odc.geobox
    # baseline >= 04.00 (since 25 Jan 2022): BOA_ADD_OFFSET = -1000
    offset = 1000 if max(float(i.properties.get("s2:processing_baseline", "0")) for i in day_items) >= 4 else 0

    def write(arr, path, nodata):
        with rasterio.open(path, "w", driver="GTiff", height=arr.shape[0], width=arr.shape[1], count=1,
                           dtype=arr.dtype, crs=gb.crs.to_wkt(), transform=gb.affine, nodata=nodata,
                           compress="deflate", tiled=True) as d:
            d.write(arr, 1)

    for b in bands:
        dn = ds[b].values
        refl = np.where(dn == 0, np.nan, (dn.astype("float32") - offset) / 10000).astype("float32")
        write(refl, out / f"S2_{b}.tif", np.nan)
    write(ds.SCL.values.astype("uint8"), out / "S2_SCL.tif", 0)
    meta = dict(prisma=str(prisma), prisma_date=str(d0), s2_date=str(best["date"]),
                cloud_pct_footprint=best["cloud"], dt_days=best["dt"], tiles=[i.id for i in day_items],
                boa_offset_removed=offset, crs=crs.to_string(), resolution_m=res, bands=bands)
    (out / "S2_metadata.json").write_text(json.dumps(meta, indent=2))
    print(f"Sentinel-2 written to {out.resolve()}")
    return out


def cmd_fetch(a):
    fetch_s2(a.prisma, a.out, a.date, a.days, a.max_cloud, a.bands, a.res)
    return 0


# =============================================================================
# 3. CO-REGISTRATION (FFT phase correlation, Kuglin & Hines 1975)
# =============================================================================
def phase_correlation(a, b, upsample_fit=True):
    """Shift (dy, dx) in pixels to apply to image b to align it on image a, and peak height."""
    a = np.where(np.isfinite(a), a, np.nanmean(a)); a = a - a.mean()
    b = np.where(np.isfinite(b), b, np.nanmean(b)); b = b - b.mean()
    win = np.outer(np.hanning(a.shape[0]), np.hanning(a.shape[1]))
    R = np.fft.fft2(a * win) * np.conj(np.fft.fft2(b * win))
    R /= np.abs(R) + 1e-12
    corr = np.fft.ifft2(R).real
    py, px = np.unravel_index(np.argmax(corr), corr.shape)
    ny, nx = corr.shape
    shift = []
    for axis, (p, n) in enumerate(((py, ny), (px, nx))):
        d = float(p)
        if upsample_fit:
            v = ((corr[(p - 1) % n, px], corr[p, px], corr[(p + 1) % n, px]) if axis == 0 else
                 (corr[py, (p - 1) % n], corr[py, p], corr[py, (p + 1) % n]))
            den = v[0] - 2 * v[1] + v[2]
            d += 0.5 * (v[0] - v[2]) / den if den != 0 else 0.0
        if d > n / 2:
            d -= n
        shift.append(d)
    return tuple(shift), corr.max()


def find_hdr(data_path):
    p = Path(data_path)
    for c in (p.with_suffix(".hdr"), Path(str(p) + ".hdr")):
        if c.exists():
            return c
    raise FileNotFoundError(f"No ENVI header for {p}")


def envi_wavelengths_nm(data_path):
    from spectral.io import envi
    wl = np.array([float(w) for w in envi.read_envi_header(str(find_hdr(data_path)))["wavelength"]])
    return wl * 1000 if wl.max() < 10 else wl


def grid_of(path, res=None):
    import rasterio
    from rasterio.transform import from_origin
    with rasterio.open(path) as s:
        if s.transform.b != 0 or s.transform.d != 0:
            raise ValueError(f"{path}: rotated geotransform - use the `local` command (AROSICS).")
        if res is None:
            return s.crs, s.transform, (s.height, s.width)
        b = s.bounds
        return s.crs, from_origin(b.left, b.top, res, res), (int((b.top - b.bottom) // res),
                                                             int((b.right - b.left) // res))


def to_grid(path, bands, grid):
    """Mean of `bands` (1-based), nodata / <=0 masked, area-averaged onto `grid`."""
    import rasterio
    from rasterio.warp import Resampling, reproject
    crs, T, shape = grid
    with rasterio.open(path) as s:
        x = s.read(bands).astype("float32")
        if s.nodata is not None and not np.isnan(s.nodata):
            x[x == s.nodata] = np.nan
        x[x <= 0] = np.nan
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            x = np.nanmean(x, axis=0)
        dst = np.full(shape, np.nan, "float32")
        reproject(x, dst, src_transform=s.transform, src_crs=s.crs, src_nodata=np.nan,
                  dst_transform=T, dst_crs=crs, dst_nodata=np.nan, resampling=Resampling.average)
    return dst


def mean_of(paths, grid):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanmean([to_grid(p, [1], grid) for p in paths], axis=0)


def measure(ref, tgt, grid, tile, label, min_valid=0.8, min_peak=0.05):
    """Tiled phase correlation. Returns a summary dict; the per-tile table is in dict['tiles']."""
    import pandas as pd
    T = grid[1]
    H, W = ref.shape
    rows = []
    for r0 in range(0, H - tile + 1, tile // 2):
        for c0 in range(0, W - tile + 1, tile // 2):
            sl = (slice(r0, r0 + tile), slice(c0, c0 + tile))
            if (np.isfinite(ref[sl]) & np.isfinite(tgt[sl])).mean() < min_valid:
                continue
            (dy, dx), pk = phase_correlation(ref[sl], tgt[sl])
            rows.append(dict(row=r0 + tile / 2, col=c0 + tile / 2,
                             x=T.c + (c0 + tile / 2) * T.a, y=T.f + (r0 + tile / 2) * T.e,
                             dy=dy, dx=dx, peak=pk))
    t = pd.DataFrame(rows, columns=["row", "col", "x", "y", "dy", "dx", "peak"])
    t = t[t.peak >= min_peak]
    for c in ("dy", "dx"):
        if len(t):
            med = t[c].median(); mad = 1.4826 * (t[c] - med).abs().median() + 1e-6
            t = t[(t[c] - med).abs() <= 3 * mad]
    if t.empty:
        raise RuntimeError(f"[{label}] no valid tile - check overlap / clouds, or lower the tile size.")
    t = t.assign(step=label, dX_m=t.dx * T.a, dY_m=t.dy * T.e)
    dy, dx = float(t.dy.median()), float(t.dx.median())
    spread = float(max(t.dy.quantile(.9) - t.dy.quantile(.1), t.dx.quantile(.9) - t.dx.quantile(.1)))
    # does an affine trend (shift = a + b*x + c*y) explain the variation?
    if len(t) >= 6:
        A = np.c_[np.ones(len(t)), (t.x - t.x.mean()) / 1e3, (t.y - t.y.mean()) / 1e3]
        res = []
        for c in ("dy", "dx"):
            coef, *_ = np.linalg.lstsq(A, t[c].values, rcond=None)
            r = t[c].values - A @ coef
            res.append(np.quantile(r, .9) - np.quantile(r, .1))
        spread_aff = float(max(res))
    else:
        spread_aff = np.nan
    return dict(step=label, n_tiles=len(t), res_m=T.a, dy_px=dy, dx_px=dx,
                dX_m=dx * T.a, dY_m=dy * T.e, spread_px=spread, spread_after_affine_px=spread_aff,
                tiles=t)


def plot_tiles(results, backgrounds, path):
    """Quiver map of the per-tile shifts (one panel per step)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    n = len(results)
    fig, axs = plt.subplots(1, n, figsize=(6 * n, 6))
    axs = np.atleast_1d(axs)
    for ax, r, bg in zip(axs, results, backgrounds):
        t = r["tiles"]
        v = np.nanpercentile(bg, [2, 98])
        ax.imshow(bg, cmap="gray", vmin=v[0], vmax=v[1])
        mag = np.hypot(t.dX_m, t.dY_m)
        q = ax.quiver(t.col, t.row, t.dx, -t.dy, mag, cmap="viridis", angles="xy",
                      scale_units="xy", scale=1 / 10, width=0.004)
        fig.colorbar(q, ax=ax, shrink=0.7, label="shift (m)")
        ax.set_title(f"{r['step']}  (arrows x10)\nmedian dX={r['dX_m']:+.0f} m, dY={r['dY_m']:+.0f} m, "
                     f"spread {r['spread_px']:.2f} px")
        ax.set_axis_off()
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def shift_envi_header(data_path, dX, dY):
    hdr = find_hdr(data_path)
    backup = hdr.with_name(hdr.name + ".orig")
    if not backup.exists():
        shutil.copy2(hdr, backup)
    txt = hdr.read_text()
    m = re.search(r"map\s+info\s*=\s*\{([^}]*)\}", txt, re.I)
    if not m:
        raise ValueError("No 'map info' in header (GLT / lat-lon georef?): geocode the cube first.")
    f = [v.strip() for v in m.group(1).split(",")]
    if any("rotation" in v.lower() for v in f):
        raise ValueError("Rotated 'map info' - use the `local` command (AROSICS).")
    f[3] = f"{float(f[3]) + float(dX):.4f}"
    f[4] = f"{float(f[4]) + float(dY):.4f}"
    hdr.write_text(txt[:m.start(1)] + ", ".join(f) + txt[m.end(1):])
    aux = Path(str(data_path) + ".aux.xml")
    if aux.exists():
        print(f"WARNING: {aux} may override the header georeferencing - delete it.")
    print(f"Header updated: {hdr}  (backup: {backup})")


def coregister(pan, cube, s2_dir, apply=False, tol_m=10.0):
    import pandas as pd
    s2 = Path(s2_dir)
    s2_vis = [s2 / f"S2_{b}.tif" for b in ("B02", "B03", "B04")]
    s2_nir, s2_swir = s2 / "S2_B08.tif", s2 / "S2_B11.tif"
    for f in s2_vis + [s2_nir]:
        if not f.exists():
            raise FileNotFoundError(f"{f} missing - run the `fetch` command first.")

    wl = envi_wavelengths_nm(cube)
    vis = [int(i) + 1 for i in np.where((wl >= 400) & (wl <= 700))[0]]
    nir = int(np.argmin(abs(wl - 842))) + 1
    swir = int(np.argmin(abs(wl - 1610))) + 1
    print(f"cube: {len(wl)} bands | pseudo-PAN {len(vis)} bands 400-700 nm | "
          f"NIR #{nir} ({wl[nir-1]:.0f} nm) | SWIR #{swir} ({wl[swir-1]:.0f} nm)")

    g10, g30 = grid_of(pan, res=10), grid_of(cube)
    ref_a, ref_c = mean_of(s2_vis, g10), to_grid(s2_nir, [1], g30)
    rows = [measure(ref_a, to_grid(pan, [1], g10), g10, 128, "A  PAN->S2 vis"),
            measure(to_grid(pan, [1], g30), to_grid(cube, vis, g30), g30, 64, "B  cube->PAN"),
            measure(ref_c, to_grid(cube, [nir], g30), g30, 64, "C  cube NIR->S2 B08")]
    if s2_swir.exists() and wl.max() > 1500:
        rows.append(measure(to_grid(s2_swir, [1], g30), to_grid(cube, [swir], g30), g30, 64,
                            "C' cube SWIR->S2 B11"))
    base = Path(cube).with_name(Path(cube).stem)
    pd.concat([x["tiles"] for x in rows]).to_csv(str(base) + "_coreg_tiles.csv", index=False)
    try:
        plot_tiles([rows[0], rows[2]], [ref_a, ref_c], str(base) + "_coreg_shifts.png")
        print(f"Shift map: {base}_coreg_shifts.png")
    except Exception as e:
        print(f"(shift map skipped: {e})")
    r = pd.DataFrame([{k: v for k, v in x.items() if k != "tiles"} for x in rows]).set_index("step")
    print("\n" + r.round(2).to_string())

    tX = r.loc["A  PAN->S2 vis", "dX_m"] + r.loc["B  cube->PAN", "dX_m"]
    tY = r.loc["A  PAN->S2 vis", "dY_m"] + r.loc["B  cube->PAN", "dY_m"]
    cX, cY = r.loc["C  cube NIR->S2 B08", ["dX_m", "dY_m"]]
    print(f"\nTotal cube->S2 via PAN : dX = {tX:+.1f} m, dY = {tY:+.1f} m")
    print(f"Direct cube NIR->S2    : dX = {cX:+.1f} m, dY = {cY:+.1f} m")
    ok = True
    if np.hypot(tX - cX, tY - cY) > tol_m:
        print(f"WARNING: PAN route and direct route disagree by > {tol_m} m - inspect before applying.")
        ok = False
    if "C' cube SWIR->S2 B11" in r.index:
        sX, sY = r.loc["C' cube SWIR->S2 B11", ["dX_m", "dY_m"]]
        if np.hypot(sX - cX, sY - cY) > 0.5 * g30[1].a:
            print("WARNING: VNIR and SWIR shifts differ by > 0.5 px - detectors misaligned; correct separately.")
            ok = False
    if (r.spread_px > 0.5).any():
        aff = r.loc["C  cube NIR->S2 B08", "spread_after_affine_px"]
        print("WARNING: shift varies across the scene (> 0.5 px) - see the shift map.")
        if aff <= 0.5:
            print(f"  -> an affine trend explains it (residual spread {aff:.2f} px): use the "
                  "`warp` command instead of --apply.")
        else:
            print(f"  -> not a simple affine trend (residual spread {aff:.2f} px): use the "
                  "`warp` command (it tests polynomial and local models).")
        ok = False

    report = dict(shift_total_m=dict(dX=float(tX), dY=float(tY)),
                  table=r.reset_index().to_dict("records"),
                  consistent=ok, applied=False)
    if apply:
        shift_envi_header(cube, tX, tY)
        chk = measure(to_grid(s2_nir, [1], g30), to_grid(cube, [nir], g30), g30, 64, "residual")
        print(f"Residual cube NIR->S2: dX = {chk['dX_m']:+.1f} m, dY = {chk['dY_m']:+.1f} m")
        report.update(applied=True, residual_m=dict(dX=chk["dX_m"], dY=chk["dY_m"]))
    else:
        print("\n(dry run - add --apply to write the correction into the cube header)")
    rep = Path(cube).with_name(Path(cube).stem + "_coreg_report.json")
    rep.write_text(json.dumps(report, indent=2, default=float))
    print(f"Report: {rep}")
    return report


def cmd_coreg(a):
    coregister(a.pan, a.cube, a.s2, a.apply, a.tol)
    return 0


def cmd_run(a):
    s2 = Path(a.out)
    if a.refetch or not (s2 / "S2_B08.tif").exists():
        fetch_s2(a.pan, s2, a.date, a.days, a.max_cloud, None, 10, date_from=(a.cube,))
    else:
        print(f"Using existing Sentinel-2 in {s2} (add --refetch to download again)")
    coregister(a.pan, a.cube, s2, a.apply, a.tol)
    return 0


# =============================================================================
# 3b. GEOMETRIC CORRECTION WITH A SHIFT MODEL (shift varying across the scene)
#     poly1 = affine, poly2 / poly3 = polynomial, local = smoothed local medians + TPS
# =============================================================================
def _design(u, v, deg):
    cols = [np.ones_like(u)]
    for d in range(1, deg + 1):
        for k in range(d + 1):
            cols.append(u ** (d - k) * v ** k)
    return np.stack(cols, axis=1)


def fit_poly(t, deg):
    """Robust polynomial fit of dX, dY (m) as functions of (x, y) in km."""
    xm, ym = float(t.x.mean()), float(t.y.mean())
    A = _design((t.x.values - xm) / 1e3, (t.y.values - ym) / 1e3, deg)
    X, Y = t.dX_m.values, t.dY_m.values
    keep = np.ones(len(t), bool)
    for _ in range(5):
        cx, *_ = np.linalg.lstsq(A[keep], X[keep], rcond=None)
        cy, *_ = np.linalg.lstsq(A[keep], Y[keep], rcond=None)
        r = np.hypot(X - A @ cx, Y - A @ cy)
        new = r <= 3 * 1.4826 * np.median(r[keep]) + 1.0
        if (new == keep).all():
            break
        keep = new
    m = dict(kind=f"poly{deg}", deg=deg, xm=xm, ym=ym, cx=cx.tolist(), cy=cy.tolist())
    return _score(m, t, keep)


def fit_local(t, step_m=1000.0, radius_m=2500.0, min_n=6):
    """Median of the tile shifts in a moving disc, on a regular grid (robust, smooth)."""
    from scipy.interpolate import griddata
    from scipy.spatial import cKDTree
    gx = np.arange(t.x.min(), t.x.max() + step_m, step_m)
    gy = np.arange(t.y.min(), t.y.max() + step_m, step_m)
    GX, GY = np.meshgrid(gx, gy)
    tree = cKDTree(np.c_[t.x.values, t.y.values])
    X, Y = t.dX_m.values, t.dY_m.values
    DX, DY = np.full(GX.shape, np.nan), np.full(GX.shape, np.nan)
    for idx, (px, py) in enumerate(zip(GX.ravel(), GY.ravel())):
        nb = tree.query_ball_point((px, py), radius_m)
        if len(nb) >= min_n:
            DX.flat[idx], DY.flat[idx] = np.median(X[nb]), np.median(Y[nb])
    ok = np.isfinite(DX)
    if ok.sum() < 4:
        raise RuntimeError("not enough tiles for a local model")
    pts = np.c_[GX[ok], GY[ok]]
    DX = griddata(pts, DX[ok], (GX, GY), method="nearest")
    DY = griddata(pts, DY[ok], (GX, GY), method="nearest")
    m = dict(kind="local", gx=gx.tolist(), gy=gy.tolist(), dx=DX.tolist(), dy=DY.tolist(),
             step_m=step_m, radius_m=radius_m)
    r = np.hypot(X - eval_model(m, t.x.values, t.y.values)[0], Y - eval_model(m, t.x.values, t.y.values)[1])
    keep = r <= 3 * 1.4826 * np.median(r) + 1.0
    return _score(m, t, keep)


def eval_model(m, x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    if m["kind"].startswith("poly"):
        A = _design((x.ravel() - m["xm"]) / 1e3, (y.ravel() - m["ym"]) / 1e3, m["deg"])
        return (A @ np.array(m["cx"])).reshape(x.shape), (A @ np.array(m["cy"])).reshape(x.shape)
    from scipy.interpolate import RegularGridInterpolator
    gx, gy = np.array(m["gx"]), np.array(m["gy"])
    pts = np.c_[np.clip(y.ravel(), gy[0], gy[-1]), np.clip(x.ravel(), gx[0], gx[-1])]
    fx = RegularGridInterpolator((gy, gx), np.array(m["dx"]))
    fy = RegularGridInterpolator((gy, gx), np.array(m["dy"]))
    return fx(pts).reshape(x.shape), fy(pts).reshape(x.shape)


def _score(m, t, keep):
    ex, ey = eval_model(m, t.x.values, t.y.values)
    r = np.hypot(t.dX_m.values - ex, t.dY_m.values - ey)[keep]
    m.update(n=int(keep.sum()), n_total=len(t), rmse_m=float(np.sqrt(np.mean(r ** 2))),
             p90_m=float(np.quantile(r, .9)))
    return m


def _hdr_fields(text, keys):
    out = {}
    for k in keys:
        m = re.search(rf"^[ \t]*{re.escape(k)}[ \t]*=[ \t]*(\{{.*?\}}|[^\n]*)", text, re.I | re.M | re.S)
        if m:
            out[k] = m.group(0).strip()
    return out


def copy_envi_metadata(src_hdr, dst_hdr):
    """Carry wavelengths, FWHM, band names, scale factors... over to the warped cube header."""
    keys = ["wavelength units", "wavelength", "fwhm", "band names", "data ignore value",
            "reflectance scale factor", "data gain values", "data offset values",
            "acquisition time", "bbl"]
    src = _hdr_fields(Path(src_hdr).read_text(errors="ignore"), keys)
    txt = Path(dst_hdr).read_text(errors="ignore")
    for k, line in src.items():
        old = _hdr_fields(txt, [k])
        if k in old:
            txt = txt.replace(old[k], line)
        else:
            txt = txt.rstrip("\n") + "\n" + line + "\n"
    Path(dst_hdr).write_text(txt)


def warp_model(cube, m, out, resampling="near", fmt="ENVI", n_gcp=30, chunk=16):
    """Resample the cube onto a north-up grid aligned on Sentinel-2, with GCPs generated from
    the shift model (exact polynomial for poly*, thin-plate spline for local)."""
    import math
    import rasterio
    from affine import Affine
    from rasterio.control import GroundControlPoint
    from rasterio.warp import Resampling, reproject
    with rasterio.open(cube) as src:
        T, W, H = src.transform, src.width, src.height
        C, R = np.meshgrid(np.linspace(0, W, n_gcp), np.linspace(0, H, n_gcp))
        X = T.c + C * T.a + R * T.b
        Y = T.f + C * T.d + R * T.e
        dX, dY = eval_model(m, X, Y)
        Xn, Yn = X + dX, Y + dY
        gcps = [GroundControlPoint(row=float(r), col=float(c), x=float(x), y=float(y))
                for r, c, x, y in zip(R.ravel(), C.ravel(), Xn.ravel(), Yn.ravel())]
        res = abs(T.a)
        left, right = math.floor(Xn.min() / res) * res, math.ceil(Xn.max() / res) * res
        bottom, top = math.floor(Yn.min() / res) * res, math.ceil(Yn.max() / res) * res
        dstT = Affine(res, 0, left, 0, -res, top)
        dw, dh = int(round((right - left) / res)), int(round((top - bottom) / res))
        nodata = src.nodata if src.nodata is not None else 0
        prof = dict(driver=fmt, width=dw, height=dh, count=src.count, dtype=src.dtypes[0],
                    crs=src.crs, transform=dstT, nodata=nodata)
        if fmt == "GTiff":
            prof.update(compress="deflate", tiled=True, BIGTIFF="IF_SAFER")
        else:
            prof.update(interleave="bsq")
        opts = ({"METHOD": "GCP_TPS"} if m["kind"] == "local"
                else {"METHOD": "GCP_POLYNOMIAL", "MAX_GCP_ORDER": m["deg"]})
        rs = getattr(Resampling, {"near": "nearest"}.get(resampling, resampling))
        with rasterio.open(out, "w", **prof) as dst:
            for b0 in range(1, src.count + 1, chunk):
                idx = list(range(b0, min(b0 + chunk, src.count + 1)))
                arr = np.full((len(idx), dh, dw), nodata, dtype=src.dtypes[0])
                reproject(src.read(idx), arr, gcps=gcps, src_crs=src.crs, src_nodata=nodata,
                          dst_transform=dstT, dst_crs=src.crs, dst_nodata=nodata,
                          resampling=rs, **opts)
                dst.write(arr, idx)
                print(f"  bands {idx[-1]}/{src.count}", end="\r")
            print()
    if fmt == "ENVI":
        Path(str(out) + ".aux.xml").unlink(missing_ok=True)
        copy_envi_metadata(find_hdr(cube), find_hdr(out))


def _need_s2(s2_dir):
    s2 = Path(s2_dir)
    if not (s2 / "S2_B08.tif").exists():
        raise SystemExit(f"Sentinel-2 not found in '{s2.resolve()}' - pass --s2 with the full path "
                         "of the folder containing S2_B08.tif (created by `fetch` / `run`).")
    return s2


def _report_check(chk, g, label, out, ref):
    print(f"Check {label}: median dX={chk['dX_m']:+.1f} m, dY={chk['dY_m']:+.1f} m, "
          f"spread {chk['spread_px']:.2f} px ({chk['spread_px'] * g[1].a:.0f} m)")
    try:
        plot_tiles([chk], [ref], str(out) + "_check_shifts.png")
        print(f"Check map: {out}_check_shifts.png")
    except Exception as e:
        print(f"(check map skipped: {e})")


def verify_cube(cube_out, cube_ref_wl, s2_dir):
    """Remaining shift of a corrected hyperspectral cube: NIR band vs Sentinel-2 B08 (30 m grid)."""
    s2 = _need_s2(s2_dir)
    wl = envi_wavelengths_nm(cube_ref_wl)
    nir = int(np.argmin(abs(wl - 842))) + 1
    g = grid_of(cube_out)
    ref = to_grid(s2 / "S2_B08.tif", [1], g)
    chk = measure(ref, to_grid(cube_out, [nir], g), g, 64, "check: corrected cube NIR -> S2 B08")
    _report_check(chk, g, "corrected cube NIR -> S2 B08", cube_out, ref)
    return chk


def verify_pan(pan_out, s2_dir):
    """Remaining shift of a corrected PAN: vs mean of Sentinel-2 B02-B04 on a 10 m grid."""
    s2 = _need_s2(s2_dir)
    g = grid_of(pan_out, res=10)
    ref = mean_of([s2 / f"S2_{b}.tif" for b in ("B02", "B03", "B04")], g)
    chk = measure(ref, to_grid(pan_out, [1], g), g, 128, "check: corrected PAN -> S2 visible")
    _report_check(chk, g, "corrected PAN -> S2 visible", pan_out, ref)
    return chk


def cmd_verify(a):
    if a.pan:
        verify_pan(a.pan, a.s2)
    if a.cube:
        verify_cube(a.cube, a.cube, a.s2)
    if not (a.pan or a.cube):
        raise SystemExit("give --cube and/or --pan")
    return 0


def _select_model(tt, model_arg, label):
    kinds = ["poly1", "poly2", "poly3", "local"] if model_arg == "auto" else [model_arg]
    models = []
    for k in kinds:
        try:
            models.append(fit_local(tt) if k == "local" else fit_poly(tt, int(k[-1])))
        except Exception as e:
            print(f"  ({k} skipped: {e})")
    print(f"\n[{label}] shift models fitted on {len(tt)} tiles:")
    print("  model   tiles used   RMSE (m)   P90 (m)")
    for m in models:
        print(f"  {m['kind']:<6}  {m['n']:>5}/{m['n_total']:<5}  {m['rmse_m']:8.1f}  {m['p90_m']:8.1f}")
    best_p90 = min(m["p90_m"] for m in models)
    m = next(x for x in models if x["p90_m"] <= max(10.0, 1.15 * best_p90))   # simplest adequate
    print(f"-> using {m['kind']} (residual P90 {m['p90_m']:.1f} m)")
    if m["p90_m"] > 20:
        print("  WARNING: residual still > 20 m - check the shift map for clouds / changes / water.")
    return m, models


def _out_path(src, out_arg):
    src = Path(src)
    out = Path(out_arg) if out_arg else src.with_name(src.stem + "_coreg" + src.suffix)
    fmt = "GTiff" if out.suffix.lower() in (".tif", ".tiff") else "ENVI"
    out_hdr = out.with_suffix(".hdr") if out.suffix else Path(str(out) + ".hdr")
    if out.resolve() == src.resolve() or (fmt == "ENVI" and out_hdr.resolve() == find_hdr(src).resolve()):
        raise SystemExit(f"output {out} would overwrite the input or its header: choose another name.")
    return out, fmt


def cmd_warp(a):
    """Correct the hyperspectral cube and/or the PAN with the same set of measurements:
    PAN model  = PAN->S2 tiles (step A)
    cube model = PAN->S2 tiles + constant cube->PAN offset (step B)   [--source pan, default]
               or cube NIR->S2 tiles (step C)                          [--source direct]"""
    import pandas as pd
    _need_s2(a.s2)
    cube = Path(a.cube)
    tiles_csv = Path(a.tiles) if a.tiles else cube.with_name(cube.stem + "_coreg_tiles.csv")
    if not tiles_csv.exists():
        print("No tile table yet - measuring first (coreg dry run)...")
        coregister(a.pan, a.cube, a.s2, apply=False)
    t = pd.read_csv(tiles_csv)
    A = t[t.step.str.startswith("A")].copy()
    B = t[t.step.str.startswith("B")]
    jobs = []
    if a.target in ("hsi", "both"):
        if a.source == "pan":
            tt = A.copy(); tt["dX_m"] += B.dX_m.median(); tt["dY_m"] += B.dY_m.median()
        else:
            tt = t[t.step.str.startswith("C ")].copy()
        jobs.append(("hsi", cube, tt, a.out))
    if a.target in ("pan", "both"):
        jobs.append(("pan", Path(a.pan), A, a.out_pan))

    for kind, src, tt, out_arg in jobs:
        out, fmt = _out_path(src, out_arg)
        m, models = _select_model(tt, a.model, "hyperspectral cube" if kind == "hsi" else "PAN")
        print(f"Warping {kind.upper()} -> {out} ({fmt}, resampling={a.resampling}) ...")
        warp_model(src, m, out, a.resampling, fmt)
        chk = verify_cube(out, cube, a.s2) if kind == "hsi" else verify_pan(out, a.s2)
        keep = {k: v for k, v in m.items() if k not in ("dx", "dy", "gx", "gy")}
        rep = dict(target=kind, model=keep,
                   candidates=[{k: x[k] for k in ("kind", "rmse_m", "p90_m")} for x in models],
                   source=a.source if kind == "hsi" else "pan", input=str(src), output=str(out),
                   resampling=a.resampling,
                   check=dict(dX_m=chk["dX_m"], dY_m=chk["dY_m"], spread_px=chk["spread_px"]))
        Path(str(out) + "_warp_report.json").write_text(json.dumps(rep, indent=2, default=float))
    return 0


# =============================================================================
# 4. AROSICS LOCAL (non-rigid) FALLBACK
# =============================================================================
def cmd_local(a):
    from arosics import COREG_LOCAL
    wl = envi_wavelengths_nm(a.cube)
    nir = int(np.argmin(abs(wl - 842))) + 1
    crl = COREG_LOCAL(str(Path(a.s2) / "S2_B08.tif"), str(a.cube), grid_res=a.grid_res,
                      window_size=(a.window, a.window), max_shift=a.max_shift, r_b4match=1,
                      s_b4match=nir, nodata=(np.nan, 0), path_out=str(a.out), fmt_out="GTIFF",
                      align_grids=True, match_gsd=False, resamp_alg_deshift="cubic",
                      out_crea_options=["COMPRESS=DEFLATE", "TILED=YES", "BIGTIFF=IF_SAFER"], q=False)
    crl.correct_shifts()
    tie = crl.CoRegPoints_table
    v = tie[tie["OUTLIER"] == False]  # noqa: E712
    print(f"{len(v)}/{len(tie)} valid tie points | mean shift X={v['X_SHIFT_M'].mean():+.1f} m, "
          f"Y={v['Y_SHIFT_M'].mean():+.1f} m")
    print(f"Co-registered cube -> {a.out}")
    return 0


# =============================================================================
# CLI
# =============================================================================
def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--unsafe-ssl", action="store_true",
                   help="disable GDAL certificate checks (Windows 'revocation status unknown' errors)")
    sub = p.add_subparsers(dest="cmd", required=True)

    c = sub.add_parser("check", help="verify the environment")
    c.add_argument("--online", action="store_true", help="also test Sentinel-2 access")
    c.add_argument("--profile", choices=["auto", "full", "coreg"], default="auto",
                   help="full = hywap env, coreg = hywap-coreg env (auto: from env name)")
    c.set_defaults(func=cmd_check)

    def s2_args(x):
        x.add_argument("--date", help="PRISMA date YYYY-MM-DD (else read from file name / header)")
        x.add_argument("--days", type=int, default=15, help="search window +/- days")
        x.add_argument("--max-cloud", type=float, default=40, help="max tile cloud %% for the search")

    f = sub.add_parser("fetch", help="download Sentinel-2 L2A over a PRISMA scene")
    f.add_argument("--prisma", required=True, help="PRISMA PAN GeoTIFF or ENVI cube")
    f.add_argument("--out", default="s2")
    f.add_argument("--bands", nargs="+", default=S2_BANDS)
    f.add_argument("--res", type=float, default=10)
    s2_args(f)
    f.set_defaults(func=cmd_fetch)

    def coreg_args(x):
        x.add_argument("--pan", required=True, help="PRISMA panchromatic GeoTIFF")
        x.add_argument("--cube", required=True, help="PRISMA hyperspectral ENVI data file (.dat/.img)")
        x.add_argument("--apply", action="store_true", help="write the correction into the cube header")
        x.add_argument("--tol", type=float, default=10.0, help="agreement tolerance between estimates (m)")

    g = sub.add_parser("coreg", help="co-register PRISMA on existing Sentinel-2 files")
    coreg_args(g)
    g.add_argument("--s2", default="s2", help="folder with S2_B02.tif ... S2_B11.tif")
    g.set_defaults(func=cmd_coreg)

    r = sub.add_parser("run", help="fetch Sentinel-2 + co-register")
    coreg_args(r)
    r.add_argument("--out", default="s2", help="Sentinel-2 folder")
    r.add_argument("--refetch", action="store_true")
    s2_args(r)
    r.set_defaults(func=cmd_run)

    f2 = sub.add_parser("warp", aliases=["affine"],
                        help="correct a shift varying across the scene -> new resampled cube")
    f2.add_argument("--pan", required=True)
    f2.add_argument("--cube", required=True)
    f2.add_argument("--s2", default="s2")
    f2.add_argument("--target", choices=["both", "hsi", "pan"], default="both",
                    help="what to correct: both (default), hsi = cube only, pan = PAN only")
    f2.add_argument("--out", help="output cube (default <cube>_coreg, ENVI; .tif -> GeoTIFF)")
    f2.add_argument("--out-pan", help="output PAN (default <pan>_coreg)")
    f2.add_argument("--model", default="auto", choices=["auto", "poly1", "poly2", "poly3", "local"],
                    help="auto = simplest model that fits (default)")
    f2.add_argument("--source", choices=["pan", "direct"], default="pan",
                    help="pan = PAN->S2 tiles (dense, default); direct = cube NIR->S2 tiles")
    f2.add_argument("--resampling", default="near", choices=["near", "bilinear", "cubic"],
                    help="near keeps original spectra (default)")
    f2.add_argument("--tiles", help="tile CSV from a previous coreg run (default: auto)")
    f2.set_defaults(func=cmd_warp)

    v = sub.add_parser("verify", help="measure the remaining shift of a corrected cube")
    v.add_argument("--cube", help="corrected hyperspectral cube (e.g. <cube>_coreg)")
    v.add_argument("--pan", help="corrected PAN (e.g. <pan>_coreg)")
    v.add_argument("--s2", default="s2")
    v.set_defaults(func=cmd_verify)

    l = sub.add_parser("local", help="AROSICS local co-registration (writes a new GeoTIFF cube)")
    l.add_argument("--cube", required=True)
    l.add_argument("--s2", default="s2")
    l.add_argument("--out", required=True)
    l.add_argument("--grid-res", type=int, default=40)
    l.add_argument("--window", type=int, default=64)
    l.add_argument("--max-shift", type=int, default=10)
    l.set_defaults(func=cmd_local)

    a = p.parse_args()
    configure_ssl(getattr(a, "unsafe_ssl", False))
    try:
        sys.exit(a.func(a))
    except Exception as e:
        if is_schannel_error(e):
            print(f"\nERROR: {e}\n-> {SCHANNEL_HINT}")
            sys.exit(1)
        raise


if __name__ == "__main__":
    main()
