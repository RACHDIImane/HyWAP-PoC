# Quality-control results

Figures and tables only. No satellite imagery (PRISMA licence; Sentinel-2 is re-downloaded on demand).

| File | Produced by | Content |
|---|---|---|
| `S2_metadata.json` | `fetch` / `run` | Sentinel-2 reference scene (date, tiles, cloud %, CRS) |
| `before/coreg_shifts.png` | `run` / `coreg` | measured shifts before correction (PAN → S2, cube → S2) |
| `before/coreg_tiles.csv` | `run` / `coreg` | per-tile shifts (position, dx, dy, correlation peak) |
| `before/coreg_report.json` | `run` / `coreg` | summary: median shift, spread, PAN/direct consistency |
| `after/hsi_warp_report.json` | `warp` | model chosen for the cube, candidate models, residual check |
| `after/pan_warp_report.json` | `warp` | same for the PAN |
| `after/hsi_check_shifts.png` | `warp` / `verify` | residual shifts of the corrected cube (NIR vs S2 B08) |
| `after/pan_check_shifts.png` | `warp` / `verify` | residual shifts of the corrected PAN (vs S2 B02–B04) |
| `after/check_summary.txt` | `verify` (console) | the two `Check corrected …` lines |
