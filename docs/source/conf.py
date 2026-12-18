# Configuration file for the Sphinx documentation builder.

import datetime
import os
import subprocess

# -- Project information

project = 'EPICC'
copyright = f'2025-{datetime.date.today().year}, Cahn lab'
author = 'Jonathan Cahn'


def _release():
    """The EPICC version these pages describe, from the git tags.

    A Read the Docs build of a tag (a release, or ``stable``) shows that tag;
    any other build (``latest``, a pull request, a local build) shows the last
    tag before it, marked as development.
    """
    if os.environ.get('READTHEDOCS_VERSION_TYPE') == 'tag':
        tag = os.environ.get('READTHEDOCS_GIT_IDENTIFIER', '')
        if tag:
            return tag.removeprefix('v')
    try:
        tag = subprocess.run(
            ['git', 'describe', '--tags', '--abbrev=0'],
            cwd=os.path.dirname(os.path.abspath(__file__)),
            capture_output=True, text=True, check=True,
        ).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return 'development'
    return f"{tag.removeprefix('v')} (development)"


release = _release()
version = release

# -- General configuration

extensions = [
    'sphinx.ext.duration',
    'sphinx.ext.doctest',
    'sphinx.ext.autodoc',
    'sphinx.ext.autosummary',
]

templates_path = ['_templates']

# -- Options for HTML output

html_theme = 'sphinx_rtd_theme'
html_static_path = ['_static']
html_js_files = ['external-links.js']

# -- Options for EPUB output
epub_show_urls = 'footnote'
