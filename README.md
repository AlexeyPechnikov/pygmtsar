[![View on GitHub](https://img.shields.io/badge/GitHub-View%20on%20GitHub-blue)](https://github.com/AlexeyPechnikov/pygmtsar)
[![Available on pypi](https://img.shields.io/pypi/v/pygmtsar.svg)](https://pypi.python.org/pypi/pygmtsar/)
[![Docker](https://badgen.net/badge/icon/docker?icon=docker&label)](https://hub.docker.com/r/pechnikov/pygmtsar)
[![DOI](https://zenodo.org/badge/398018212.svg)](https://zenodo.org/badge/latestdoi/398018212)
[![Support on Patreon](https://img.shields.io/badge/Patreon-Support-orange.svg)](https://www.patreon.com/pechnikov)

## InSAR.dev: The Successor to PyGMTSAR

PyGMTSAR is production-ready and remains available, but new development continues in **[InSAR.dev](https://insar.dev)**, a Python ecosystem for SAR and InSAR processing. PyGMTSAR requires GMTSAR binaries, supports Sentinel-1 only, and its performance on Google Colab is now degraded. InSAR.dev processes Sentinel-1 and NISAR data per burst or swath on a common geocoded grid, stores results in cloud-native Zarr v3, and runs on all CPU cores: locally on macOS, Linux and Windows, on Google Colab, on GitHub runners, in Docker containers, and even on a Raspberry Pi.

| Package | Description | License |
|---------|-------------|---------|
| [insardev](https://github.com/AlexeyPechnikov/insardev/tree/main/insardev) | Core interferometric processing and analysis | InSARdev-SAL-1.0 |
| [insardev_pygmtsar](https://github.com/AlexeyPechnikov/insardev/tree/main/insardev_pygmtsar) | Sentinel-1 and NISAR SLC preprocessing | BSD 3-Clause |
| [insardev_toolkit](https://github.com/AlexeyPechnikov/insardev/tree/main/insardev_toolkit) | Utility functions and helper tools | BSD 3-Clause |

The BSD-licensed packages are free for any use, like PyGMTSAR. The insardev core package is free for personal and educational use; funded academic, institutional or professional use requires a [subscription](https://pechnikov.dev).

## InSAR.dev NISAR and Sentinel-1 Live Examples on Google Colab

All examples run on free Google Colab instances (2 slow vCPUs, 12 GB of RAM), although free sessions can disconnect before long runs complete. A Google Colab subscription provides larger runtimes, where complete InSAR and PolSAR analyses often take just a few minutes. To save time, preprocess the data at a lower resolution, or use NISAR frequency B, and reuse the saved Zarr stacks; rerun the same pipeline at full resolution when needed.

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/drive/1Sl0gUW693FNRuyZlePR-gy3IFaybmMlX?usp=sharing) **Mexico City Subsidence, Mexico.** NISAR L-band frequency A/B split-spectrum HH time series analysis.

<img src="https://raw.githubusercontent.com/AlexeyPechnikov/insardev/main/assets/NisarL_Mexico_City_Subsidence.jpg" width="80%" />

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/drive/1QREa6Edg-yV79jDYHx6IBlegNjP6iDsU?usp=sharing) **NISAR L-band HH/HV.** RGB composite, HH interferogram, and unwrapped phase.

<img src="https://raw.githubusercontent.com/AlexeyPechnikov/insardev/main/assets/NisarLB.jpg" width="80%" />

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/drive/1v_XQmHI2ox2LHRDLY3kxFK97IKQUKWZI?usp=sharing) **Anak Krakatau Eruption, Indonesia (2026).** Animated NISAR L-band HH/HV composite of the Krakatau archipelago, seen through the ash plume and clouds of the 4–8 September eruption: nine acquisitions from June to October 2026, with only a 22 × 22 km crop of each frame downloaded (0.65 GB for the whole series).

<img src="https://raw.githubusercontent.com/AlexeyPechnikov/insardev/main/assets/Krakatau_Eruption_2026.webp" width="80%" />

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/drive/1iIvllZPzzZQFdLoTw3PI51nYjTS83LxZ?usp=sharing) **Gastein Valley, Austria (2023–2026).** Persistent and distributed scatterer (PS/DS) line-of-sight velocity around Bad Gastein from 91 Sentinel-1 dates, geocoded at full resolution on an 8 × 2 m grid and exported to GeoPackage.

<img src="https://raw.githubusercontent.com/AlexeyPechnikov/insardev/main/assets/Gastein_Valley_PSDS_Velocity.jpg" width="80%" />

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/drive/1vM7nVEFRUs9XvSFsrTmAQdYOG9bnd-AZ?usp=sharing) **Lake Sarez Landslides, Tajikistan (2017).** Line-of-sight velocity of the landslides in the Pamir Mountains from 19 Sentinel-1 dates, computed directly from the phase of every date without interferogram pairs or phase unwrapping, and compared with [Nardini et al. (2024)](https://doi.org/10.1007/s10346-024-02214-y).

<img src="https://raw.githubusercontent.com/AlexeyPechnikov/insardev/main/assets/Lake_Sarez_Landslides_2017.jpg" width="80%" />

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/drive/1WEutnqPzsYno4qC9EDP_8rohqugZrGji?usp=sharing) **Iran–Iraq Earthquake (2017).** Results compared with GMTSAR, SNAP and GAMMA outputs. Also illustrates burst search by area, date and attributes.

<img src="https://raw.githubusercontent.com/AlexeyPechnikov/insardev/main/assets/Iran%E2%80%93Iraq_Earthquake_2017.jpg" width="80%" />

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/drive/17h8OdohGO9XuHUY_jkwSFu2IrD7uUsPU?usp=sharing) **Central Türkiye Earthquakes (2023).** Interferogram covering two consecutive Sentinel-1 scenes (56 bursts).

<img src="https://raw.githubusercontent.com/AlexeyPechnikov/insardev/main/assets/T%C3%BCrkiye_Earthquakes_2023_intf.jpg" width="80%" />

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/drive/1X6xZIvtNdRYUMAOo5ESFLr3wdl1lQm0j?usp=sharing) **La Cumbre Volcano Eruption, Galápagos, Ecuador (2020).** Deformation of Fernandina Island caused by the January 2020 fissure eruption, mapped by a single unwrapped Sentinel-1 interferogram and compared with the map published by the Instituto Geofísico, Escuela Politécnica Nacional (IG-EPN).

<img src="https://raw.githubusercontent.com/AlexeyPechnikov/insardev/main/assets/La_Cumbre_Volcano_Eruption_2020.jpg" width="80%" />

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/drive/1mJXzvMokjRPTX9bZxBgEI5YYcTqUGM-q?usp=sharing) **Pico do Fogo Volcano Eruption, Cape Verde (2014).** Deformation of Fogo Island from one of the first Sentinel-1 TOPS interferograms of a volcanic eruption, compared with [González et al. (2015)](https://doi.org/10.1002/2015GL066003).

<img src="https://raw.githubusercontent.com/AlexeyPechnikov/insardev/main/assets/Pico_do_Fogo_Volcano_Eruption_2014.jpg" width="80%" />

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/drive/1jDdGWlNUI4upclLKDsezcVjLjIuD-rkK?usp=sharing) **Imperial Valley Subsidence, CA USA (2015).** SBAS velocity map from a Sentinel-1 time series stack, using the same bursts as the GMTSAR ['Sentinel-1 TOPS Time Series' example](http://topex.ucsd.edu/gmtsar/tar/S1A_Stack_CPGF_T173.tar.gz). Interactive result: [Imperial_Valley_2015.html](https://insar.dev/ui/Imperial_Valley_2015_ipyleaflet.html).

<img src="https://raw.githubusercontent.com/AlexeyPechnikov/insardev/main/assets/Imperial_Valley_Subsidence.jpg" width="80%" />

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/drive/1ip5PEHo4ZWCQWkHRFHGzpLcEHzk_Wala?usp=sharing) **Golden Valley Subsidence, CA USA (2021).** SBAS velocity map detecting subsidence exceeding 5 cm/year near the Antelope Valley Freeway in Santa Clarita, CA, reproducing the EarthDaily [Sentinel-1 Technical Series](https://earthdaily.com/blog/sentinel-1-targeted-analysis).

<img src="https://raw.githubusercontent.com/AlexeyPechnikov/insardev/main/assets/Golden_Valley_Subsidence.jpg" width="80%" />

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/drive/1Jh3VQ7JqL7dTP0130fjxImL3dVj5Uw42?usp=sharing) **Erzincan Elevation, Türkiye (2019).** DEM generation from a single Sentinel-1 interferometric pair, reproducing the 29-page ESA tutorial [DEM generation with Sentinel-1 IW](https://step.esa.int/docs/tutorials/S1TBX%20DEM%20generation%20with%20Sentinel-1%20IW%20Tutorial.pdf).

<img src="https://raw.githubusercontent.com/AlexeyPechnikov/insardev/main/assets/T%C3%BCrkiye_Elevation_2019_ele.jpg" width="80%" />

## InSAR.dev Premium Examples

InSAR.dev Premium modules add the precise ECEF preprocessor, PolSAR phase optimization, advanced per-date atmospheric trends, radiometric calibration, and more. The notebooks open for everyone on Google Colab; rerunning them requires an active Premium subscription, see [pechnikov.dev](https://pechnikov.dev).

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/drive/1JMY9ocwgyajLVTXfd_5YsfEk-OEgrShf?usp=sharing) **Gastein Valley, Austria (2023–2026).** PS/DS line-of-sight velocity from 91 dual-polarization Sentinel-1 dates with PolSAR phase optimization: 7,950 PS and 178,418 DS, down to power line pylons hidden in vegetation.

<img src="https://raw.githubusercontent.com/AlexeyPechnikov/insardev/main/assets/InSARdevPremium_GasteinValley.jpg" width="80%" />

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/drive/12TNEvOq4SpVR1fsCtLsfpx26wGWx4fOf?usp=sharing) **Surat Basin, Queensland: Corner Reflectors of FRM4SAR TN-200 (2016).** Reproduces FRM4SAR TN-200 with the precise ECEF preprocessor: 40 corner reflectors of the Geoscience Australia survey geocoded with and without ERA5 troposphere and CODE ionosphere corrections, and the residual between each reflector peak and its expected position.

<img src="https://raw.githubusercontent.com/AlexeyPechnikov/insardev/main/assets/InSARdevPremium_TN200CR.jpg" width="80%" />

## About PyGMTSAR

<img src="assets/logo.jpg" width="15%" />

PyGMTSAR (Python InSAR) provides reproducible Sentinel-1 interferometry, from single interferograms to multi-year SBAS, PSI and PSI-SBAS analysis. It automatically retrieves Sentinel-1 SLC scenes and bursts, DEMs and orbits, computes interferograms and correlation, performs time series analysis, and provides 3D visualization. PyGMTSAR is BSD-licensed and free for any use. For local processing, install it from [PyPI](https://pypi.python.org/pypi/pygmtsar) or use the [Docker images](https://hub.docker.com/r/pechnikov/pygmtsar).

<details>
<summary><b>Legacy PyGMTSAR notebooks on Google Colab</b> (performance on Google Colab is now degraded; see the InSAR.dev examples above)</summary>

- [Central Türkiye Earthquakes (2023)](https://colab.research.google.com/drive/1TARVTB7z8goZyEVDRWyTAKJpyuqZxzW2?usp=sharing)
- [Pico do Fogo Volcano Eruption, Cape Verde (2014)](https://colab.research.google.com/drive/1dDFG8BoF4WfB6tOF5sAi5mjdBKRbhxHo?usp=sharing)
- [La Cumbre Volcano Eruption, Ecuador (2020)](https://colab.research.google.com/drive/1d9RcqBmWIKQDEwJYo8Dh6M4tMjJtvseC?usp=sharing)
- [Iran–Iraq Earthquake (2017)](https://colab.research.google.com/drive/1shNGvUlUiXeyV7IcTmDbWaEM6XrB0014?usp=sharing)
- [Imperial Valley Subsidence, CA USA (2015)](https://colab.research.google.com/drive/1h4XxJZwFfm7EC8NUzl34cCkOVUG2uJr4?usp=sharing)
- [Kalkarindji Flooding, NT Australia (2024)](https://colab.research.google.com/drive/1aqAr9KWKzGx9XpVie1M000C3vUxzNDxu?usp=sharing)
- [Golden Valley Subsidence, CA USA (2021)](https://colab.research.google.com/drive/1ipiQGbvUF8duzjZER8v-_R48DSpSmgvQ?usp=sharing)
- [Lake Sarez Landslides, Tajikistan (2017)](https://colab.research.google.com/drive/1O3aZtZsTrQIldvCqlVRel13wJRLhmTJt?usp=sharing)
- [Erzincan Elevation, Türkiye (2019)](https://colab.research.google.com/drive/19PLuebOZ4gaYX5ym1H7SwUbJKfl23qPr?usp=sharing)
- [Mexico City Subsidence, Mexico (2016)](https://colab.research.google.com/drive/1yuuA1ES2ly4QG3hyPg8YYT0nnpGDiQDw?usp=sharing)

</details>

## Projects and Publications Using PyGMTSAR

See the [Projects and Publications](/pubs/README.md) page for real-world projects and academic research using PyGMTSAR. The list is not exhaustive; contact me if you would like your project or publication included.

## Resources

**Projects, e-books and notebooks on Patreon**
Documentation, use cases and additional notebooks for PyGMTSAR and InSAR.dev are available on [Patreon](https://www.patreon.com/pechnikov) and in the [Patreon shop](https://www.patreon.com/c/pechnikov/shop). Preview versions of the e-books are in this repository:

- [PyGMTSAR Introduction Preview](https://github.com/AlexeyPechnikov/pygmtsar/blob/pygmtsar2/book/PyGMTSAR_preview.pdf)
- [PyGMTSAR Gaussian Filtering Preview](https://github.com/AlexeyPechnikov/pygmtsar/blob/pygmtsar2/book/Gaussian_preview.pdf)

**Video lessons**
PyGMTSAR video lessons and educational notebooks are on [Patreon](https://www.patreon.com/collection/12458) and [YouTube](https://www.youtube.com/channel/UCSEeXKAn9f_bDiTjT6l87Lg).

**PyGMTSAR on DockerHub**
Run PyGMTSAR on macOS, Linux or Windows via [Docker images](https://hub.docker.com/r/pechnikov/pygmtsar).

**PyGMTSAR on PyPI**
Install the library from [PyPI](https://pypi.python.org/pypi/pygmtsar).

**PyGMTSAR previous versions**
The 2023 releases remain available on GitHub, PyPI, DockerHub and Google Colab, in the [PyGMTSAR 2023 repository branch](https://github.com/AlexeyPechnikov/pygmtsar/tree/pygmtsar).

**Updates**
Project news and announcements on [LinkedIn](https://www.linkedin.com/in/alexey-pechnikov/).

© Alexey Pechnikov, 2026
