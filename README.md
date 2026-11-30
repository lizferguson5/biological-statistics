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

## Citing Dytham

Every chapter cites the Dytham chapter and page numbers it draws on, as plain text.
The book itself is not included in this repository (it is copyrighted by
Wiley-Blackwell); students should use their own or a library copy.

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

## License

* **Code** (`js/`, `scripts/`, styles, Quarto configuration, GitHub workflow): [MIT License](LICENSE).
* **Text and figures**: an adaptation of Dytham, C. (2011), *Choosing and Using Statistics: A Biologist's Guide* (3rd ed.), Wiley-Blackwell. Original material © 2026 Elizabeth Ferguson, all rights reserved; material derived from Dytham remains © Calvin Dytham / Wiley-Blackwell. Linking to the published site is welcome; please contact the author before reusing the text.
* This repository does **not** include the Dytham book itself; chapters cite it by chapter and page.

See [LICENSE](LICENSE) for details.
