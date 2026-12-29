# P1 R environment validation

Validation ran in separate temporary candidate, restore, activation, and Quick Start directories. The environment was Ubuntu 24.04.5 LTS under WSL2 on x86_64, R 4.3.3, Bioconductor 3.18, and renv 1.3.1. The [lockfile](../renv.lock) contains the 58 historical packages plus renv. The [version comparison](renv-version-comparison.tsv) reports the original DESCRIPTION versions, restored versions, library isolation, and namespace load results. The [source manifest](renv-source-manifest.tsv) identifies all 59 source archives and their verified SHA-256 digests.

| Check | Result |
| --- | --- |
| Empty library restore | PASS. Ran `renv::restore(rebuild = TRUE, retry = FALSE, prompt = FALSE)` using the verified source archives and with the installed-package cache disabled. |
| Versions and namespace loading | PASS. All 58 baseline packages matched exactly and loaded from the restored library. The restored renv was 1.3.1, and `BiocManager::version()` reported 3.18. |
| Project activation | PASS. Tested the shipped activation configuration in a separate project directory pointed at the restored library. `renv::status()` reported a consistent state. |
| Data and system checks | PASS. `airway` 1.22.0 yielded 63,677 × 8 integer counts and four complete donor pairs. `GenomeInfoDbData` 1.2.11 loaded `specData`. Cairo, PNG, libcurl, and an in-memory RSQLite quick check passed. |
| Quick Start | PASS. Used the restored library and a disposable output directory. All eight outputs matched the archived primary outputs byte for byte: the complete DE table, sample QC and analysis summaries, and the five diagnostic PNGs. |

The restored environment emitted an import warning during namespace checks and Quick Start: “replacing previous import ‘S4Arrays::makeNindexFromArrayViewport’ by ‘DelayedArray::makeNindexFromArrayViewport’ when loading ‘SummarizedExperiment’”. All packages loaded successfully, Quick Start exited successfully, and its outputs matched. Package versions were retained.

The validation host provides the R distribution’s recommended packages, including Matrix 1.6-5. These packages are outside the 58-package project baseline and excluded from project snapshots. `BiocVersion` is also outside the baseline. The effective Bioconductor release is pinned in the lockfile and was checked through BiocManager. The tested host used GCC 13.3, Cairo 1.18.0, and libcurl 8.5.0.

## Run against the locked library

Use R 4.3.3 on the documented platform. In a separate test checkout, bootstrap renv 1.3.1 into a dedicated library and create an empty restore library. The validated source-cellar route uses the archives and SHA-256 digests in the source manifest. Keep the cellar and restored library outside version control. For example, define absolute paths for `P1_BOOTSTRAP_LIB`, `P1_RESTORE_LIB`, and `P1_SOURCE_CELLAR`, then run from the checkout root:

```sh
env -u R_LIBS R_LIBS_SITE=NULL R_LIBS_USER="$P1_BOOTSTRAP_LIB" \
  RENV_PATHS_CELLAR="$P1_SOURCE_CELLAR" RENV_CONFIG_CACHE_ENABLED=FALSE \
  Rscript --vanilla -e 'renv::restore(library = Sys.getenv("P1_RESTORE_LIB"),
                                    rebuild = TRUE, retry = FALSE, prompt = FALSE)'

env -u R_LIBS R_LIBS_SITE=NULL R_LIBS_USER="$P1_RESTORE_LIB" \
  Rscript --vanilla -e 'print(.libPaths()); stopifnot(getRversion() == "4.3.3",
    as.character(BiocManager::version()) == "3.18", capabilities("cairo"))'

env -u R_LIBS R_LIBS_SITE=NULL R_LIBS_USER="$P1_RESTORE_LIB" bash quick_start.sh
```

Export the three path variables so that the R process can read them. Quick Start invokes `Rscript --vanilla`, so it needs the explicit restored-library path even when the project has a renv profile. Check package versions against the comparison table before accepting any run.

This validates the dependency environment and the standalone Quick Start. An empty-library restore without the verified source cellar was not tested separately. The public GitHub clean-clone at candidate commit `d111bcf42ac7c0abeb17ba79c70a95e3bddec48f` independently downloaded the pinned source archives and verified Quick Start, paired DESeq2, and G1–G3. End-to-end reproduction of the historical GO/KEGG workflow remains unverified. Historical annotation files are separate inputs and are not delivered by the R lockfile.

## Third-party license: renv bootstrap

The [activation script](../renv/activate.R) is generated from the `inst/resources/activate.R` template in [renv 1.3.1](https://cran.r-project.org/package=renv). The [CRAN source archive](https://cran.r-project.org/src/contrib/renv_1.3.1.tar.gz) matches the recorded SHA-256 in the [source manifest](renv-source-manifest.tsv). Its DESCRIPTION records `MIT + file LICENSE`. The copyright notice below uses the year and holder listed in that archive's LICENSE. This notice applies to the renv activation script.

```text
MIT License

Copyright (c) 2026 Posit Software, PBC

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```
