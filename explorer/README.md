# Atlas explorer

Explorer of the atlas results: https://genyo-bioinformatics.github.io/sle-sjd-atlas/

- `site/`: the page, in plain HTML, CSS and JavaScript.
- `build_data.py`: builds the data the page reads from one run of the pipeline: a subsample of 50,000 cells with their UMAP coordinates, one expression file per gene and the result tables written by `pipeline_py/07_figure_data.py`.

## Build

After `pipeline_py/07_figure_data.py`, in the container:

    EXPLORER_RUN=<run folder> python3 explorer/build_data.py

It writes the site with its data as `atlas_explorer_site.tar.gz`.
