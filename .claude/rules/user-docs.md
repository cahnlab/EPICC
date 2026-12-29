---
paths:
  - "/docs/**"
  - "/.readthedocs.yaml"
---

# User documentation (`docs/`)

- The user documentation, https://epicc-documentation.readthedocs.io, is built by Sphinx from `docs/source/` (pages `index`, `installation`, `configuration`, `usage`, `output`, `faq`, `help`, `development`, `credits`; Sphinx 9.2 and sphinx-rtd-theme 3.1 pinned in `docs/requirements.txt`; the Read the Docs build, on Python 3.13, in the root `.readthedocs.yaml`). The version the pages show comes from the git tags (`_release` in `conf.py`): a Read the Docs build of a tag, or any build of a tagged commit, shows that tag, any other build the last tag marked "(development)"; `.readthedocs.yaml` fetches the tags, since Read the Docs clones only recent commits. `.gitattributes` marks `docs/` and `.readthedocs.yaml` `export-ignore`, so release tarballs (the conda recipe's source) leave them out; a clone still has them. Not to be confused with `dev/docs/`, the developer notes. Read the Docs builds `main` on its own webhook, plus a preview of every PR; no GitHub Actions workflow builds the docs, and `deploy-builder.yml` (GitHub Pages, the builder only) stays unaware of them (#188, after #182). The pages and their history came from `cahnlab/EPICC-docs`, which is no longer edited.
- The pages are written for beginners in bioinformatics first, experts second: simple words, a term explained the first time it is needed, steps a reader can follow to actually run the pipeline, and the simple case first, with details and advanced options after it (further down the page or in a section of their own). `development.rst` says the same to contributors.

- Document anything that could be useful to a user: sample-sheet columns and values, options and their defaults, `epicc` subcommands and flags, output files and paths, plots, profiles and cluster setup, installation, error messages users will meet, behaviour changes, and answers to questions users are likely to ask (a new entry in `faq.rst`). Tests, internal refactors, `dev/` files and code comments need no page change.
- Describe what users see and do (option names, defaults, examples, paths), not rule names, helpers or digests. Check defaults against `config/epicc-options.yaml` and `epicc <subcommand> --help`, not the PR description.
- Look for every other place the change touches: the same option, path or behaviour often appears in several pages (the full option list in `configuration.rst`, usage examples, the output tree in `output.rst`, the FAQ, `help.rst`). `grep -rn <name> docs/source/`, and fix or remove each place the change made wrong; old wording that is now false is worse than a missing paragraph.
- A new page goes in the toctree of `index.rst`.
- Build with no new warning, in a virtual environment of its own on Python 3.13 or later, never the `epicc` env (pip would change the packages Snakemake runs with, docutils among them): `python3 -m venv <venv>`, `<venv>/bin/pip install -r docs/requirements.txt`, then `<venv>/bin/sphinx-build -W --keep-going -b html docs/source <dir>` (a folder outside the repo, or `docs/_build/`, which is ignored). Say in the PR's Testing section whether it was built.
