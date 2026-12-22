# Carolina × Black-capped Chickadee range overlap, Missouri

This map shows where the ranges of Carolina Chickadee (*Poecile carolinensis*, CACH) and Black-capped Chickadee (*P. atricapillus*, BCCH) meet in Missouri. It is built from eBird Status & Trends model output (version year 2023).

![](chickadee_range_overlap_mo.png)

*Shading: proportion of predicted chickadees that are Carolina. Blue = Black-capped, red = Carolina. Hatching = overlap of the eBird 9 km ranges. Black line with white halo = smoothed 50% line. County outlines: US Census 2017. Basemap © OpenStreetMap contributors.*

## Data sources

| Data | Source | Notes |
|---|---|---|
| Relative abundance, CACH and BCCH | eBird Status & Trends, version year 2023, via the R package [`ebirdst`](https://CRAN.R-project.org/package=ebirdst) 4.2023.0 | Product `abundance_seasonal_mean_3km`. Both species are year-round residents, so the only season is "resident" (Jan 4 – Dec 27, 2023). 3 km cells, Equal Earth projection (EPSG:8857). |
| Ranges, CACH and BCCH | same | Product `range_smooth_9km`, layer `range`, season "resident" |
| Missouri boundary and counties | [US Census 2017 cartographic boundary file, counties 1:500,000](https://www2.census.gov/geo/tiger/GENZ2017/shp/cb_2017_us_county_500k.zip) | `STATEFP = '29'`, 115 counties |

The script downloads both data sets on its first run. The eBird files are fetched with `ebirdst_download_status()` for the species codes `carchi` and `bkcchi`. They are stored in the `ebirdst` data folder (`ebirdst_data_dir()`). The Census counties are saved to `data/`.

eBird relative abundance is a model prediction: the expected count of a species on a standardized eBird checklist. It is not a census. For how the models are built, see the [eBird Status & Trends Project website](https://ebird.org/science/status-and-trends).

### eBird access key

eBird data downloads need a free access key, which you request from eBird. Your own key is not part of this repository.

1. Request a key at <https://ebird.org/st/request>.
2. In R, run `ebirdst::set_ebirdst_access_key("YOUR_KEY")`. This saves it as `EBIRDST_KEY` in your `~/.Renviron`.
3. Restart R.

Do not put the key in the script or commit it to git.

## Methods

**1. Study area.**
- The Missouri counties are dissolved into one state polygon, reprojected to the eBird Equal Earth CRS.
- That polygon is buffered by 50 km to make the study area, so the boundary isn't cut off at the state line.
- All rasters stay on eBird's own 3 km grid. Nothing is resampled.

**2. Abundance.** Each species' year-round abundance raster is cropped and masked to the study area. Outputs: `carchi_abundance_mo.tif` and `bkcchi_abundance_mo.tif`.

**3. Proportion Carolina.**
- For each cell: proportion = CACH ÷ (CACH + BCCH).
- 1 means all Carolina and 0 means all Black-capped.
- Cells where neither species is predicted (total = 0, mostly cropland and river bottoms) are set to NA.
- Output: `carchi_proportion_mo.tif`.
- eBird abundance values shouldn't be compared across species as population sizes, because species differ in how easily they are detected. The two chickadees are similar enough to detect that the ratio is reasonable.

**4. Smoothed 50% line.** Output: gpkg layer `interface_smoothed`.
- Each species' abundance (with missing cells set to 0) is smoothed with a Gaussian kernel: σ = 9 km (3 cells), kernel radius 3σ (27 km).
- The proportion is then recomputed from the smoothed abundances, and a 0.5 contour is drawn from it.
- The abundances are smoothed, not the proportion, so cells with more chickadees carry more weight and empty cells don't create gaps.
- Contour pieces shorter than 50 km are dropped. What remains is clipped to Missouri.
- Line lengths are geodesic. Equal Earth preserves area, not distance, and planar lengths in it are about 10% too long at Missouri's latitude.
- Both parameters are set at the top of the script: `SMOOTH_SIGMA_KM` and `MIN_PIECE_KM`.

**5. Range overlap.**
- The two smoothed 9 km range polygons are clipped to the study area. Outputs: gpkg layers `carchi_range` and `bkcchi_range`.
- Their intersection is the overlap. Output: gpkg layer `range_overlap`.
- Areas are geodesic (`terra::expanse`).

**Software:**
- R 4.6, terra 1.9.46, ebirdst 4.2023.0.
- Figure styled and rendered in QGIS, in NAD83 / Conus Albers (EPSG:5070).

## Results

| Measure | Value |
|---|---|
| Missouri area | 180,545 km² |
| Range overlap inside Missouri | 15,233 km² (8% of state) |
| Missouri 3 km cells with a prediction | 18,252 |
| Mostly Black-capped (proportion < 0.25) | 45% of cells |
| Mixed (0.25–0.75) | 1% of cells |
| Mostly Carolina (proportion > 0.75) | 54% of cells |
| Smoothed 50% line in Missouri | one piece, 439 km (geodesic) |

**Where the line runs:**
- West end: the Kansas line at about 37.72° N, in Vernon County.
- East end: the Missouri–Mississippi confluence at about 38.91° N, 90.22° W.

Counties it crosses, west to east, with km inside each (Albers lengths):

| County | km | County | km |
|---|---|---|---|
| Vernon | 52.1 | Moniteau | 26.3 |
| Cedar | 7.8 | Cole | 24.9 |
| St. Clair | 44.0 | Callaway | 52.7 |
| Henry | 22.2 | Montgomery | 20.4 |
| Benton | 29.5 | Warren | 39.6 |
| Pettis | 19.8 | St. Charles | 61.3 |
| Morgan | 34.1 | St. Louis | 2.1 |

In central Missouri the line runs just south of the Missouri River, through the Jefferson City area. That matches the location of the hybrid zone in the published work below.

## Caveats

- **The sharp transition is partly a modelling effect.**
  - The genetic hybrid zone in Missouri is about 15 km wide, with introgression detectable up to about 40 km away.
  - eBird can't see hybrids. Many chickadees in the zone are reported by location or by song, and hybrids sing mixed songs.
  - So the model partly reflects where observers assume the boundary lies. The 1% "mixed" figure understates real mixing.
- **Time span.**
  - The abundance is for 2023 only.
  - The zone has been moving: northwest in Missouri between 1978–80 and 2016, though more slowly than in Pennsylvania. In St. Louis it has moved north.
- **Ranges versus abundance.** The 9 km range polygons are coarser and wider than the abundance-based line. Use the overlap polygon as "both species possible" and the 50% line as "the boundary".
- **Smoothing changes the line.** σ = 9 km is a judgement call. A larger σ gives a straighter line, and a smaller one follows local detail but brings back loops.

## Background literature

- [Limited movement of an avian hybrid zone in relation to regional variation in magnitude of climate change (*Molecular Ecology*, 2022)](https://onlinelibrary.wiley.com/doi/10.1111/mec.16727). Compares a Missouri transect with museum specimens from 1978–80.
- [Characterizing the wake of a moving hybrid zone: Carolina/Black-capped Chickadees in St. Louis, MO](https://www.researchgate.net/publication/316441026_Characterizing_the_Wake_of_a_Moving_Hybrid_Zone_The_Case_of_CarolinaBlack_Capped_Chickadees_in_St_Louis_MO)
- [Hybridization in chickadees: much to learn from familiar birds (*The Auk*)](https://doi.org/10.1093/auk/122.3.747)

## Files

| File | Contents |
|---|---|
| `make_chickadee_overlap.R` | downloads the input data and builds everything in `output/` |
| `chickadee_range_overlap_mo.png` | the figure above |
| `data/` | Census county shapefile (downloaded; not in git) |
| `output/carchi_abundance_mo.tif`, `output/bkcchi_abundance_mo.tif` | year-round relative abundance, 3 km |
| `output/carchi_proportion_mo.tif` | CACH ÷ (CACH + BCCH) |
| `output/chickadees_mo.gpkg` | layers `missouri`, `interface_smoothed`, `carchi_range`, `bkcchi_range`, `range_overlap` |

`data/` and `output/` are listed in `.gitignore`. The eBird data are not redistributed here; anyone rerunning the script downloads them with their own key.

## Rerunning

From this folder:

```
Rscript make_chickadee_overlap.R
```

Required R packages: `ebirdst` and `terra`. The script deletes and rewrites the files in `output/`.

The script uses whichever eBird version year your installed `ebirdst` provides. A newer `ebirdst` release gives a newer year, so the numbers above may change.

**Viewing the outputs in QGIS:** QGIS adopts the first layer's CRS. For eBird data that is Equal Earth centred on Greenwich, which badly skews the US. Set the project CRS to EPSG:5070.

## License and data terms

The code in this repository (`make_chickadee_overlap.R`) is released under the [MIT License](LICENSE). The license covers the code only.

- **eBird Status & Trends data** are not included here. They are subject to the [Terms of Use for eBird Status and Trends Products](https://science.ebird.org/status-and-trends/products-access-terms-of-use), which each user accepts when requesting an access key. The MIT license does not extend to them or to anything derived from them, including `chickadee_range_overlap_mo.png` and the files the script writes to `output/`. Commercial use requires prior written permission from the Cornell Lab of Ornithology.
- **US Census county boundaries** are a US government work and are in the public domain.
- **Basemap** in the figure: © OpenStreetMap contributors, available under the [Open Database License](https://www.openstreetmap.org/copyright).

## Citation

This material uses data from the eBird Status and Trends Project at the Cornell Lab of Ornithology, eBird.org. Any opinions, findings, and conclusions or recommendations expressed in this material are those of the author(s) and do not necessarily reflect the views of the Cornell Lab of Ornithology.

eBird Status and Trends Project website: <https://ebird.org/science/status-and-trends>

eBird data: Fink, D., T. Auer, A. Johnston, M. Strimas-Mackey, S. Ligocki, O. Robinson, W. Hochachka, L. Jaromczyk, C. Crowley, K. Dunham, A. Stillman, C. Davis, M. Stokowski, P. Sharma, V. Pantoja, D. Burgin, P. Crowe, M. Bell, S. Ray, I. Davies, V. Ruiz-Gutierrez, C. Wood, A. Rodewald. 2024. eBird Status and Trends, Data Version: 2023; Released: 2025. Cornell Lab of Ornithology, Ithaca, New York. <https://doi.org/10.2173/WZTW8903>

R package: Strimas-Mackey, M., S. Ligocki, T. Auer, D. Fink. *ebirdst: Access and Analyze eBird Status and Trends Data Products*. R package version 4.2023.0. <https://doi.org/10.32614/CRAN.package.ebirdst>
