# Site generation

The site is built with [Documenter.jl](https://documenter.juliadocs.org) by `julia --project=documenter documenter/make.jl` (Julia 1) into `docs/`, from the Markdown files of the repository:

- `README.md` gives the main page; each other `.md` file is a page; PDF / GIF / PNG / SVG / CSV files are copied. The sources are copied to `documenter/src` (git-ignored) and adapted: `$$...$$` becomes a `math` block, logo URLs become the local `logo-pns.png`.
- The sidebar is built from the headings at the top of each page (`# TD 1 - Titre` gives the section `TD 1` and the entry `Titre`); a file named `*-sol.md` is shown as `(solution)`.
- Math is rendered by MathJax 3 in the browser. `docs/<dir>/index.html` redirects to `docs/<dir>/<dir>.html` (old addresses of the folder pages).

The workflow `.github/workflows/pages.yml` runs this on every push to `main` and commits `docs/`. Do not edit `docs/` by hand. GitHub Pages is set to serve the branch `main`, folder `/docs`.

To keep a file off the site, list its path (one per line) in `tools/exclude.txt`.

Figures made by Julia code: the reusable workflow `.github/workflows/julia-figures.yml` extracts the Julia code of a corrigé (`tools/julia_blocks.py`), runs it in the TP folder (so that the GIF / PNG it writes land there), commits the files and, on `main`, starts `pages.yml` (a push made by a workflow does not start other workflows). It is called by `figures-tp1.yml`, `figures-tp2.yml` (Plots) and `figures-tp2-3d.yml` (GLMakie under a virtual display), each started by a change of its corrigé, by a pull request touching it, or by hand (Actions tab, `workflow_dispatch`). The site itself only copies the existing GIF / PNG files.
