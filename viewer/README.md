# Atlas viewer

A static results viewer of the atlas: plain HTML, CSS and JavaScript reading static files, with no server-side code. It is
published with GitHub Pages at https://davidn1095.github.io/sle-sjd-atlas/.

- `site/`: the page (`index.html`, `css/style.css`, `js/app.js` for the views, `js/data.js` for loading and decoding).
- `build_data.py`: builds the data of one run (a subsample of cells and per-gene expression files) and copies the result
  tables from the files the supplementary tables are built from (the output of `pipeline_py/07_figure_data.py`, in
  `<run>/07_figures/data/`), then writes the site with its data as one archive, `atlas_viewer_site.tar.gz`. No result is
  recomputed. File formats are described in its header. `VIEWER_RUN` sets the run folder and `VIEWER_OUT` the output
  folder (default `<run>/viewer_build/`).
- `publish_pages.sh`: publishes a built archive to the `gh-pages` branch.

Cell type lists are taken from the data: the Differential expression page lists the cell types with differential
expression results in any contrast and the Pathway enrichment page those with pathway results, so a cell type without
results (HSPC, too few cells per donor) is left out there. All cell types stay in the UMAPs and their legends, the home
page counts and the Cell-type composition page.

No JavaScript library is used, so there are no third-party files or licences to note. All paths are relative and the site
makes no external request; links to the data sources open only when clicked. It needs a browser with
`DecompressionStream` (Chrome/Edge 80+, Firefox 113+, Safari 16.4+).

## Build

In the atlas container (about 5 min and 4 GB), after `make_figures.sh` has written the run's `07_figures/data/`:

    VIEWER_RUN=<run folder> python3 viewer/build_data.py

## Checks

- `check_build.py <extracted site>`: decodes per-gene files against the atlas (error at most vmax/510) and compares every
  result value with the supplementary workbooks and Table 1.
- `fig4_reference.R <run>/07_figures/data <out.json>` (container): rows, row order, columns and colours of Figure 4,
  computed with the lines of 08_figures.R that build it, and the reference colours of the viewer's log2 fold change scale.
- `node test_node.mjs <extracted site> <fig4_reference.json>`: runs data.js and every view of app.js in Node with a
  minimal DOM stand-in (no browser needed), including the pathway heatmap against the Figure 4 reference. Sizes are
  checked against the constants in `site/css/style.css`, and table widths with the Helvetica font metrics
  (`test/phvr8a.afm` and `test/phvb8a.afm`, Adobe's AFM files as distributed with TeX Live in
  `fonts/afm/adobe/helvetic/`; Arial has the same widths): a width model, not a browser.

## Publish

The built site goes to the `gh-pages` branch of the public repository as a single commit with no parents and a
`.nojekyll` file; each update replaces that commit, so the data never accumulates in the history and never enters `main`.

    bash viewer/publish_pages.sh <atlas_viewer_site.tar.gz>

GitHub Pages serves the branch's root folder. After publishing, check that the served files are byte-identical to the
built ones (the home page, `data/cells.bin.gz` and a few `data/genes/<i>.bin.gz`).

## Open locally

The page loads its data with `fetch` and JavaScript modules, which browsers block for `file://` pages: serve the folder.

    tar -xzf atlas_viewer_site.tar.gz
    cd atlas_viewer
    python3 -m http.server 8000

then open http://localhost:8000.
