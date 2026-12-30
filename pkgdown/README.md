# Building the BCIFeatR documentation

The [Documentation workflow](../.github/workflows/pages.yaml) runs on each
push to `main`. It builds the package and its reference pages from the same
commit, checks the result and publishes only the generated `docs/` directory
through GitHub Pages. The GitHub Pages source must stay set to GitHub Actions.
The old `gh-pages` branch is no longer used.

To rebuild without making a commit, open the [Documentation workflow](https://github.com/Yiming-S/BCIFeatR/actions/workflows/pages.yaml)
and run it on `main`. The build job has read-only repository access. Only
the deploy job can publish the finished site.

## Local build

Run these commands from the repository root with R, Git and Pandoc on the path.
Install the package dependencies, including `gsignal`, and the documentation
tools `pkgdown`, `rmarkdown`, `knitr`, `callr`, `withr`, `fs`, `jsonlite`,
`xml2` and `yaml`.

```sh
Rscript --vanilla pkgdown/build-pages.R HEAD
```

The script reads the version from the archived package's `DESCRIPTION`.
It installs the selected commit in a temporary R library, runs
`quick-start.R` to generate the figure in `cover.R` and renders the
reference examples and tutorial. The local website template in `index.md`
provides the placeholders for the version, installation and example code.
The site lives in `docs/`. Legacy preview links under `dev/` point to the
corresponding current pages.

The `benchmark_release` setting in `build-pages.R` identifies the measured
version independently of the package version. The home page, static
comparison and sortable viewer use [the 0.4.1 results](../benchmarks/defaults-0.4.1/)
from `render.R` and `summary.csv`. The build checks the CSV version and the
README table. The viewer requests versioned asset URLs and checks the
version on every CSV row. The [0.4.0 results](../benchmarks/defaults-0.4.0/)
remain available.

Advance `benchmark_release` after a verified rerun and update the README with
`Rscript --vanilla benchmarks/defaults-0.4.1/render.R --write`.
Publishing the documentation does not rerun the EEG experiments.

For local comparison only, use `Rscript --vanilla pkgdown/build-pages.R origin/main --preview`
when the working tree contains a newer package version than `origin/main`.
This produces a separate preview under `docs/dev/`. The public workflow
always builds a single version.
