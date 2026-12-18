# HyWAP – PRISMA / Sentinel-2 co-registration

*Preprocessing module of [HyWAP](../README.md), added during the incubation phase.*

Single-file Python tool to co-register **PRISMA** products (panchromatic + hyperspectral cube, ENVI or GeoTIFF) onto **Sentinel-2 L2A**, part of the HyWAP preprocessing chain (Hyperspectral Water-stress Assessment at Parcel-level).

PRISMA L2D products typically carry geolocation errors of one to several 30 m pixels. Since parcel boundaries and reference data are aligned on Sentinel-2, the hyperspectral cube must be co-registered before any per-parcel statistics.

## Features

- **Automatic Sentinel-2 retrieval** from Microsoft Planetary Computer (no account): date search around the PRISMA acquisition, cloud scoring *over the PRISMA footprint* (SCL), bands loaded directly in the PRISMA CRS at 10 m, conversion to surface reflectance (handles the baseline ≥ 04.00 offset).
- **Sub-pixel shift measurement** by tiled FFT phase correlation, with robust outlier rejection.
- **Two-step strategy using the PAN band**: PAN (5 m) → Sentinel-2, then cube → PAN, combined in map units; independent NIR and SWIR checks (VNIR/SWIR detector consistency).
- **Correction adapted to the distortion**
  - uniform shift → translation written into the ENVI header (no resampling, spectra untouched);
  - shift varying across the scene → automatic choice among affine, polynomial (order 2–3) and local (moving median + thin-plate spline) models, resampling onto a grid aligned on Sentinel-2.
- **Quality control**: shift maps (PNG), per-tile table (CSV), JSON reports, residual check after correction.
- ENVI headers preserved (wavelengths, FWHM, band names, scale factors); input files are never overwritten.

## Installation

```bash
cd coregistration
conda env create -f environment.yml
conda activate hywap-coreg
python hywap_coreg.py check --online
```

On Anaconda installations with an old conda (< 23.10), the solver can be very slow; [Miniforge](https://github.com/conda-forge/miniforge) (installs without admin rights) with `mamba env create -f environment.yml` is recommended.

Optional, only for the `local` command (AROSICS):

```bash
conda install -n hywap-coreg -c conda-forge arosics
```

## Usage

```bash
# 1. measure (downloads Sentinel-2 automatically, does not modify the cube)
python hywap_coreg.py run --pan PRISMA_PAN --cube PRISMA_HSI --date 2021-03-24

# 2a. uniform shift (spread < 0.5 px): write the translation into the cube header
python hywap_coreg.py coreg --pan PRISMA_PAN --cube PRISMA_HSI --s2 s2 --apply

# 2b. shift varying across the scene: model + resampling of the cube AND the PAN
#     (new files <name>_coreg; --target hsi|pan to correct only one of them)
python hywap_coreg.py warp --pan PRISMA_PAN --cube PRISMA_HSI --s2 s2 --resampling bilinear
```

- Check corrected products again at any time: `python hywap_coreg.py verify --cube PRISMA_HSI_coreg --pan PRISMA_PAN_coreg --s2 s2`
- For ENVI files, pass the **data file** (`.dat`, `.img` or no extension), not the `.hdr`.
- `--date` is only needed if the acquisition date is not in the file name (`…YYYYMMDD…`) or header.
- Windows: if Sentinel-2 reads fail with `schannel: the revocation status is unknown` (network blocking certificate revocation checks), add `--unsafe-ssl` **before** the sub-command. It relaxes certificate checks for GDAL image reads only (public Sentinel-2 data); STAC searches stay verified.
- `python hywap_coreg.py <command> -h` lists all options.

### Resampling choice (`warp`)

| `--resampling` | Residual geometric error | Spectra |
|---|---|---|
| `near` (default) | up to ± ½ pixel (≈ 15 m) | original values kept |
| `bilinear` | a few metres | slightly mixed between neighbours |

### Workflow applied to the PoC scene

1. `run` – Sentinel-2 retrieval (scene 2 days from the PRISMA acquisition, < 1 % cloud over the footprint) and shift measurement (dry run). The shift varied across the scene (≈ 60 → 160 m from east to west) and was not explained by an affine trend, so a single translation was not adequate.
2. `warp` – a 2nd-order polynomial shift model (selected automatically; fit residual P90 ≈ 5 m) applied to both the **PAN** and the **hyperspectral cube**, bilinear resampling onto grids aligned on Sentinel-2.
3. `verify` – residual shift of the corrected PAN (vs. S2 B02–B04) and cube (vs. S2 B08).

## Outputs

| File | Content |
|---|---|
| `s2/S2_B02.tif … S2_B11.tif, S2_SCL.tif` | Sentinel-2 reference (reflectance, PRISMA CRS, 10 m) |
| `s2/S2_metadata.json` | scene used (date, tiles, cloud %, offset) |
| `<cube>_coreg_shifts.png` | map of the measured shifts |
| `<cube>_coreg_tiles.csv` | shift of every tile (position, dx, dy, peak) |
| `<cube>_coreg_report.json` | summary of the measurement |
| `<cube>_coreg`, `<pan>_coreg` (+ `.hdr`) | corrected cube and PAN (`warp`) |
| `<cube>_coreg_check_shifts.png`, `…_warp_report.json` | residual check after correction |

## Results (quality control)

The [`results/`](results/) folder holds the quality-control products of the PoC scene (figures and tables only, no imagery): shift maps before / after correction, per-tile measurements, model and verification reports. See [`results/README.md`](results/README.md).

## Method

1. **Reference**: Sentinel-2 L2A scene closest in time with the lowest cloud cover over the PRISMA footprint.
2. **Measurement**: FFT phase correlation (Kuglin & Hines, 1975) on overlapping tiles, Hann window, parabolic sub-pixel peak fit; tiles with insufficient valid data or weak correlation peaks are discarded, then outliers are removed (3 × MAD).
   - A: PAN vs. mean of S2 B02–B04, on a 10 m grid
   - B: cube (mean of bands 400–700 nm) vs. PAN, on the 30 m cube grid
   - C / C′: cube NIR (≈ 842 nm) vs. B08 and SWIR (≈ 1610 nm) vs. B11 (independent checks)
3. **Diagnosis**: median shift, spatial spread of the shifts, and residual spread after an affine fit.
4. **Correction**: header translation, or shift model (affine / polynomial / local, simplest adequate one) + resampling onto a north-up grid aligned on Sentinel-2; AROSICS local co-registration as an alternative.
5. **Verification**: the shift is measured again on the corrected cube.

## Limitations

- Requires map-projected (geocoded) inputs; swath products georeferenced only by lat/lon grids must be geocoded first.
- Phase correlation needs image structure: large water bodies, clouds or strong land-cover changes between the two dates reduce the number of valid tiles.
- Choose a Sentinel-2 date close to the PRISMA acquisition (default search window ± 15 days).

## Data

No satellite imagery is distributed in this repository, neither original nor co-registered PRISMA products (subject to the ASI data policy). Sentinel-2 data are re-downloaded on demand from Microsoft Planetary Computer (Copernicus open data); `s2/S2_metadata.json` records the exact scene used, so the reference is reproducible.

## Acknowledgements

- The phase-correlation routine is adapted from the *Advanced analytics* notebook of the NSA hyperspectral course (2026).
- Kuglin, C. D., & Hines, D. C. (1975). The phase correlation image alignment method. *Proc. IEEE Int. Conf. on Cybernetics and Society*, 163–165.
- Scheffler, D., et al. (2017). AROSICS: An automated and robust open-source image co-registration software for multi-sensor satellite data. *Remote Sensing*, 9(7), 676.
- Sentinel-2 access: Microsoft Planetary Computer, `odc-stac`, `pystac-client`.

## License

MIT – see [LICENSE](../LICENSE).
