# Statistics for Biologists: a Companion Text for Biological Statistics Courses

A Quarto book that adapts Dytham's *Choosing and Using Statistics* into a
plain-language companion text for Biological Statistics courses, with new
figures, interactive figures, biology examples, and statistical tables.

Adapted from: Dytham, C. (2011). *Choosing and Using Statistics: A Biologist's
Guide* (3rd ed.). Wiley-Blackwell. ISBN 978-1-4051-9839-4.

## Structure

| File | Contents |
|---|---|
| `_quarto.yml` | Book settings, chapter order, theme |
| `_variables.yml` | Course name and the link to the full Dytham text |
| `index.qmd` | Welcome page |
| `01-…` to `19-…` | Chapters, grouped by course unit and week (Units 1–4, then "Putting it together") |
| `appendix-*.qmd` | Statistical tables (collapsible), symbols and notation, assumptions of the tests |
| `apps.qmd` | Guide to the interactive course apps on GitHub Pages |
| `js/interactives.js` | In-page interactive figures (plain JavaScript, no libraries) |
| `glossary.qmd`, `references.qmd` | Glossary and chapter-to-Dytham page map |
| `images/` | All figures (PNG) |
| `scripts/make_figures.py` | Regenerates every figure (Python: numpy, scipy, matplotlib) |
| `files/` | The full Dytham PDF (linked from every chapter, with page-level links) |
| `.github/workflows/publish.yml` | Builds and publishes the site on every push |

## Publish on GitHub Pages

1. Create a new repository (for example `lizferguson5/biological-statistics`) and push this folder to `main`.
2. In the repo go to **Settings > Pages** and set **Source** to **GitHub Actions**.
3. The workflow renders the book and publishes it at
   `https://lizferguson5.github.io/biological-statistics/`.

If you use a different repo name, update `repo-url` in `_quarto.yml`.

## Edit locally

Install [Quarto](https://quarto.org), then from this folder:

```bash
quarto preview      # live preview in your browser
quarto render       # build the site into docs/
```

To change a figure, edit `scripts/make_figures.py` and run
`python scripts/make_figures.py`.

## The full Dytham text

The PDF is in `files/` and every chapter links to the exact page it draws on
(`…pdf#page=N`, where PDF page = book page + 18). The textbook is copyrighted.
If the repository is public and you'd rather not host the PDF there, point
`dytham-pdf` in `_variables.yml` at your Canvas copy and delete the file.

## Interactive figures

Each widget is placed in a chapter with:

```markdown
::: {.ix data-ix="ci-sim"}
:::
```

Available widgets: `mean-median`, `sd-steps`, `sampling`, `dist-explorer`,
`normal`, `clt`, `ci-sim`, `power`, `test-mechanics`, `two-sample`, `anova`,
`correlation`, `chisq-gof`, `contingency`, `test-chooser`.

The course name shown in the text is set by `course` in `_variables.yml`.
