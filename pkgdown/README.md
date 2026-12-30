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

The [benchmark directory](../benchmarks/defaults-0.4.0/) contains the measured
0.4.0 results. The build uses `summary.csv` for the home page, the static
comparison and the sortable viewer. It checks that the README table matches
the CSV. After a verified rerun, regenerate that table with
`Rscript --vanilla benchmarks/defaults-0.4.0/render.R --write`.
Publishing documentation does not rerun the EEG experiments.

For local comparison only, use `Rscript --vanilla pkgdown/build-pages.R origin/main --preview`
when the working tree contains a newer package version than `origin/main`.
This produces a separate preview under `docs/dev/`. The public workflow
always builds a single version.
