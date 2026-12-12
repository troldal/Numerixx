# Documentation

The root `CLAUDE.md` describes the documentation's layout and its build targets; the deriv book
(`docs/deriv-book/`) has its own `CLAUDE.md`. How much theory a manual page holds, and what goes in the book instead,
is in `docs/design.md`, Documentation; the manual's rules, roles and process are in `docs/sphinx/CLAUDE.md`. This file
holds the voice of the walkthroughs, and how the user manual (`docs/sphinx/`) makes its figures.

## The voice of the walkthroughs

A walkthrough (`docs/<module>/WALKTHROUGH.md`) explains a module's header to the user, so that they understand code
that Claude wrote. The voice is that of the design manual in `C:\Dev\PEDM` (its `.planning/book-plan.md` 5.1 and
`book-plan/voice.md`), adapted to code; the manual's own rule of short sentences (`docs/sphinx/CLAUDE.md`) does not
apply here.

- **A colleague explaining the code at the desk**, patiently and without pomp. The reader knows C++ and calculus well;
  a C++23 feature that is not everyday C++, and a term of numerical analysis (ulp, truncation error, a tableau), is
  explained at first use.
- **Each sentence carries a whole step of the argument**, with the words that join it to the next ("because", "so",
  "which means"). Where in doubt, the longer sentence: a sentence compressed to save words hides its message. One
  complete thought to a sentence, and a new sentence only where the thought changes; a qualification, cause or
  consequence stands next to what it changes.
- **The reader is "you"** wherever that reads naturally. No contractions ("does not", "it is"). British English,
  -ise spellings; identifiers and quoted compiler messages keep their own spelling.
- **Wit from the content only**: a wry remark where the code or a measurement offers one (a check that a compiler
  forced, a precision that is false), each carrying a judgement, and never a run of them. Delete the remark: if the
  reader loses a judgement it stays, if only the rhythm, it goes.
- **Concrete**: say what goes wrong (the sum becomes inf - inf, a static_assert fails to compile), not that
  "problems can arise".
- **Code may act**: a function checks, returns, calls; the compiler rejects. Code has no will ("the engine insists",
  "the tableau wants"), and the text does not act ("section 9 shows"; give the reference in brackets instead).
- **The signs of machine-written prose** to avoid (PEDM `book-plan.md` 5.1, which describes each): the clincher (a
  short dramatised sentence, often without a verb); the compressed sentence; the counted opener ("three things");
  contrast for effect ("not X but Y" where it does not inform); rhythm in place of content; stage directions and
  stress ("note that", "simply", "here is", italics); inflated words; ideas cut loose from what they change; the
  staged run-up ("What X does decide is ..."); the sentence that only restates the one before; the heading written
  for effect (a heading is a label); two names for one thing; mannered phrasing; the same shape of remark repeated
  across the document.
- **The review**: an independent Codex language review of the document (read-only, without earlier reviews), a voice
  pass on its findings that changes wording only, then a check of the pass's diff for changed facts.

## Plots in the manual

A figure is drawn by matplotlib when the manual is built, on the site as SVG and in the PDF as vector graphics, from
data a tested program checked. A model to follow is the figure of the default method's panels in `quadrature/index.md`,
with `examples/quadrature_panels.cpp` and `plots/quadrature_panels.py` (`PHASE8_PLAN.md`); `PHASE7_PLAN.md` records why
figures are built this way. The manual's rule holds for figures too: every number comes from a program built and run as
a test.

### 1. The data: an example program

`docs/sphinx/examples/<name>.cpp`, built and run as the test `numerixx_docs_example_<name>` (the glob in
`tests/CMakeLists.txt`; no CMake change). It computes the data with the library, prints it as CSV and compares it
with the table it holds in a raw string, as the programs compare the output their pages quote (`examples/printed.hpp`):

```cpp
if (!docs::capture(argv[0])) return 100;
// ... compute, then print the table: a header line, then one row per point
std::println("request,left,right");
constexpr std::string_view panels_table = R"(
request,left,right
...
)";
if (!(docs::printed() == docs::quoted(panels_table))) return 1;
```

- No file I/O beyond `printed.hpp`: the examples also run under node (Emscripten), where a file of the source tree
  cannot be read. The table lives in the program, and the script reads it from there.
- The table must be the same on every toolchain, since CI compares it on all of them: compute with `+ - * /` and
  `std::sqrt` (correctly rounded), not a libm function's last bits (`std::log10`, `std::exp`), and keep data that do
  depend on them out of the table, or plot the bounds the program asserts.
- To fill the table: build the program and run it once; it prints the table to its `.out` file (`printed.hpp`) and to
  stderr, and fails until the raw string matches. Paste the printed lines between `R"(` and `)";`.
- `main` also asserts every claim the page's text, alt text and caption make about the figure, each with its own
  return code: the table pins the numbers, the asserts pin the sentences.

### 2. The drawing: a script

`docs/sphinx/plots/<name>.py`, run by `matplotlib.sphinxext.plot_directive` (`conf.py`). It reads the table from the
program's raw string, splitting on the marker, and draws only that:

```python
here = Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()
source = here.parent / "examples" / "<name>.cpp"
table = source.read_text(encoding="utf-8").split('<name>_table = R"(\n', 1)[1].split(')";', 1)[0]
rows = [line.split(",") for line in table.strip().splitlines()[1:]]
```

- The plot directive runs the script from its own folder, without `__file__`; a run by hand has it.
- No number typed into the script that the table holds (a legend's total is summed from the rows).
- One figure serves the dark site and the white page: `savefig.transparent`, text, axes and ticks in grey `#757470`
  (4.7:1 on white, 3.7:1 on the dark site), font size 9, about 7 x 3.2 inches. Series colours must pass the dataviz
  skill's validator (`validate_palette.js`) with `--mode light` and `--mode dark`: blue `#3987e5` and orange `#d95926`
  do; a third colour is validated with them first. Text in the text grey, never in a series colour; a legend for two
  series or more.
- Preview before building: run the script through `uv run --no-project --managed-python --python 3.14
  --with-requirements docs/sphinx/requirements.txt` and save it on `#fcfcfb` and on `#1a1a19` to see both surfaces.

### 3. The page: the directive

Inside an `{eval-rst}` block, the path from `docs/sphinx/`:

````md
```{eval-rst}
.. plot:: plots/<name>.py
   :alt: Plain text: what the figure shows, with its numbers, true of the table.
   :caption: The caption may use :math:`1/\sqrt{x}` and ``code``.
```
````

- Not MyST's `{plot}`: matplotlib's directive inserts reStructuredText into the document, which MyST's directives do
  not support (`MockStateMachine has not yet implemented attribute 'insert_input'`).
- The path is from `docs/sphinx/` (`plot_basedir` in `conf.py`): under MyST the directive does not resolve one from
  the page's folder, and a leading `/` is the drive's root on Windows.
- The directive takes no `:name:`, so a figure cannot be cited by number: the text says "the figure", in the
  paragraph after it. The PDF keeps each figure where the text puts it (`figure_align` H in `conf.py`); the site's CSS
  (`_static/numerixx.css`) gives it the content column's full width.
- Words for both media (the language rules in `docs/sphinx/CLAUDE.md`): "the figure", never "below" for something not adjacent.

### 4. Checks before a commit

- The program on the five toolchains (`ctest --preset <preset> -R <name>`; WSL from a copy, as the root file says).
- `numerixx_docs` and `numerixx_docs_pdf`, with no warning; then look at the figure on the site
  (`build/<preset>/docs/public/html`) and in the PDF (`build/<preset>/docs/public/pdf/numerixx.pdf`).
- `docs-reviewer` on the page, the program and the script.

### Dependencies

matplotlib and its dependencies are pinned in `docs/sphinx/requirements.txt` with the rest, each release at least two
weeks old. To update them: pick the versions, then check that `uv pip compile --python 3.14` on the pinned list
resolves to exactly that list (nothing added, nothing changed) before the docs build.
