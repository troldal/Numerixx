"""Sphinx settings for the Numerixx documentation (docs/sphinx/PHASE2_PLAN.md).

The CMake target numerixx_docs writes Doxygen's XML and runs Sphinx through uv with requirements.txt, passing the XML
folder in NUMERIXX_DOXYGEN_XML. Breathe renders the reference from that XML, with the patch and the checks of the
local extension _ext/numerixx_breathe.py.
"""

import os
import sys
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent / "_ext"))

project = "Numerixx"
html_title = "Numerixx"
# Lumina (sphinx-lumina-theme): dark by default; Sphinx's own search, since the theme's default, Pagefind, needs a
# tool of its own; no SEO metadata or sitemap until the site has a public URL.
html_theme = "lumina"
html_theme_options = {
    "dark_mode_default": "dark",
    "search_backend": "sphinx",
    "disable_seo": "true",
    "wide_layout": "always",
    # The logo already spells the name, so the header shows it alone; Lumina swaps the files with its theme toggle.
    "light_logo": "numerixx-logo-light.svg",
    "dark_logo": "numerixx-logo-dark.svg",
    "logo_only": "true",
}
html_favicon = "_static/favicon.svg"
# Wider still, so that the examples' code blocks need no horizontal scroll bar (_static/numerixx.css).
html_static_path = ["_static"]
html_css_files = ["numerixx.css"]
# The theme loads sphinx-sitemap, which warns without html_baseurl, the site's public URL.
suppress_warnings = ["sitemap.configuration"]
extensions = ["breathe", "myst_parser", "numerixx_breathe", "numerixx_latex", "matplotlib.sphinxext.plot_directive"]
# Figures drawn by matplotlib at build time from plots/*.py (PHASE7_PLAN.md): SVG on the site, PDF in the PDF manual,
# without the directive's links to the script and to other formats.
plot_formats = ["svg", "pdf"]
plot_html_show_formats = False
plot_html_show_source_link = False
plot_include_source = False
# A page names its script from this folder ("plots/<name>.py"): under MyST the directive does not resolve a path from
# the page's own folder, and a leading / is the drive's root on Windows.
plot_basedir = str(Path(__file__).parent)
exclude_patterns = ["PHASE*.md", "CLAUDE.md", "reviews", "examples", "_ext"]

# One source, two manuals (PHASE6_PLAN.md). The PDF build passes -t pdf: its root is manual.md, whose toctree makes
# each page a chapter, with introduction.md (index.md's text without its toctrees) first. index.md cannot be the PDF's
# root, since the LaTeX builder would put every page inside its last section, and each root is excluded from the
# other build.
if tags.has("pdf"):
    root_doc = "manual"
    exclude_patterns += ["index.md"]
else:
    exclude_patterns += ["manual.md", "introduction.md"]
latex_documents = [("manual", "numerixx.tex", "Numerixx", "Kenneth Troldal Balslev", "manual", True)]
# A4, no blank pages before chapters, and code small enough that the examples' 120-column lines fit the text width,
# as on the site. A link to a chapter or a section prints its page, since a printed reader cannot follow it
# (_ext/numerixx_latex.py keeps the page off the C++ names). The CMake target passes the project's version as
# release, for the title page.
latex_elements = {
    "papersize": "a4paper",
    "extraclassoptions": "openany,oneside",
    # The logo's typeface family: IBM Plex Serif for text and Plex Sans for Sphinx's sans headings (CTAN's plex). Code
    # keeps Sphinx's txtt: Plex Mono is 14% wider, and the examples' 115 columns fit the text width only in txtt.
    # At 95%, since Plex's x-height is larger than Times': its text looks no larger and sets less wide.
    "fontpkg": r"\usepackage[scale=0.95]{plex-serif}\usepackage[scale=0.95]{plex-sans}"
               r"\renewcommand{\ttdefault}{txtt}",
    # A C++ name in the text may break after "::", never between its two colons: Sphinx breaks inline code only after
    # . , ; ? ! /, and in Plex's wider text a line or a table cell with nxx::deriv::BackwardRidders ran into the margin.
    # The colon joins Sphinx's list, which makes it active in inline code and turns it off where it must (URLs), and
    # its active meaning offers a break only after the second colon of a pair, at a penalty that makes it a last resort.
    # The \relax ends the colon's character code: without it TeX reads on through the \ifx for the code's end, and
    # takes the space after the colon as that end, so "no root: no_sign_change" printed as "no root:no_sign_change".
    # Table cells are set ragged right: a justified narrow column spread a line such as "or nxx::deriv::" across its
    # width. Sphinx wraps every cell in varwidth, a minipage that restores justified text and then calls this hook.
    "preamble": r"""
\makeatletter
\newif\ifnxx@colonpair
\def\nxx@colon{\futurelet\nxx@next\nxx@colon@}
\def\nxx@colon@{\char`\:\relax\ifx\nxx@next\nxx@colon\global\nxx@colonpairtrue
  \else\ifnxx@colonpair\global\nxx@colonpairfalse\penalty5000\relax\fi\fi}
\g@addto@macro\sphinxbreaksafteractivelist{\do\:}
\g@addto@macro\sphinxbreaksviaactive{\lccode`\~=`\:\lowercase{\let~}\nxx@colon\lccode`\~=`\~}
\def\@@vwid@minipagerestore{\raggedright}
\makeatother
""",
    # Lumina's colours: headings and links in a darker emerald than its accent #10b981, which is too light for text on
    # paper (2.5:1 on white, this one 5.5:1); notes framed in the accent on its pale green, with a deeper green title
    # bar; code on the site's grey.
    "sphinxsetup": "hmargin=2cm, vmargin=2.5cm, TitleColor={HTML}{047857}, InnerLinkColor={HTML}{047857}, "
                   "OuterLinkColor={HTML}{047857}, pre_background-TeXcolor={HTML}{F4F5F4}, "
                   "pre_border-TeXcolor={HTML}{E4E4E7}, div.note_border-TeXcolor={HTML}{10B981}, "
                   "div.note_background-TeXcolor={HTML}{EAF6EF}, div.note_title-background-TeXcolor={HTML}{D4EFE1}, "
                   "div.note_title-foreground-TeXcolor={HTML}{047857}",
    "fvset": r"\fvset{fontsize=\footnotesize}",
    # The default chapter style (fncychap's Bjarne) sets titles in capitals, which would misspell nxx::real.
    "fncychap": "",
    # The index's two columns are narrower than names such as std::formatter<nxx::quadrature::Failure<T>>::format.
    "printindex": r"\footnotesize\raggedright\printindex",
    # A figure stays where the text puts it, beside the paragraph about it, instead of floating to another page.
    "figure_align": "H",
}
latex_show_pagerefs = True
# The title page's logo, as PDF since pdflatex includes no SVG (make_logo.py writes it beside the site's SVGs).
latex_logo = "_static/numerixx-logo.pdf"
# Formulas in $...$ and $$...$$, rendered by MathJax from its CDN (a site read offline shows the TeX); anchors on
# headings down to level 3, so that links such as basics.md#results resolve.
myst_enable_extensions = ["dollarmath"]
myst_heading_anchors = 3

breathe_projects = {"numerixx": os.environ["NUMERIXX_DOXYGEN_XML"]}
breathe_default_project = "numerixx"
breathe_show_include = False
primary_domain = "cpp"
highlight_language = "cpp"

# Every C++ name must resolve, except those with nothing to link to: the namespace nxx, the standard library, the
# detail concepts the requires clauses name (Doxygen's HTML shows them as text too), and the formatters' base class,
# which Doxygen writes without its std::.
nitpicky = True
nitpick_ignore_regex = [(r"cpp:identifier", r"nxx|std(::.*)?|(nxx::(\w+::)?)?detail(::.*)?|formatter<string_view>|string_view")]

# Doxygen 1.18 writes a <conceptparts> element that Breathe 5.1 does not know; it reads the rest of the concept.
warnings.filterwarnings("ignore", message=r'.*unexpected element "conceptparts"')
