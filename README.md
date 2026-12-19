# Cardboard Slicer – slice a 3D model into lasercut layers

Slices a 3D model (STL, OBJ, PLY) into horizontal layers and exports the cut
contours per cardboard sheet as **DXF** and/or **SVG** – ready for LightBurn,
Inkscape, RDWorks, Trotec JobControl and others.

The layers are cut as **stacked solid shapes**: every disc is cut flat from
cardboard and glued on top of the previous one until the complete object is
built.

With `--interlock` the model is instead cut into two families of flat plates
that **weave together like flat-pack furniture** – no glue needed for the
core structure (see [Interlock mode](#interlock-mode-slot-together-plates)).

A German version of this document is available in [README-de.md](README-de.md).

<a id="contents"></a>
## Contents

- [How it works](#how-it-works)
  - [Layering mode (`--layer`)](#layering-mode---layer)
  - [Interlocking mode (`--interlock`)](#interlocking-mode---interlock)
  - [Unfolding mode (`--unfold`)](#unfolding-mode---unfold)
- [Installation](#installation)
- [Usage](#usage)
  - [Important parameters](#important-parameters)
  - [Examples](#examples)
- [Interlock mode (slot-together plates)](#interlock-mode-slot-together-plates)
  - [Reconstructing interlock sheets](#reconstructing-interlock-sheets)
  - [Verify by reconstructing](#verify-by-reconstructing)
  - [Verify the reconstruction automatically](#verify-the-reconstruction-automatically)
  - [Color convention for laser software](#color-convention-for-laser-software)
- [Unfold mode (papercraft nets)](#unfold-mode-papercraft-nets)
  - [Layers and colors for the laser](#layers-and-colors-for-the-laser)
  - [Verify by folding back](#verify-by-folding-back)
- [Cutting notes](#cutting-notes)
- [Translations (i18n)](#translations-i18n)
- [Tests](#tests)

<a id="how-it-works"></a>
## How it works

Cardboard Slicer has three modes, selected with one flag each:

| Mode | Flag | What it produces |
| --- | --- | --- |
| Layering | `--layer` | stacked horizontal layers, glued over dowels (default when no mode flag is given) |
| Interlocking | `--interlock` | two families of weaving plates held together by slots - no glue needed |
| Unfolding | `--unfold` | a papercraft net with fold lines, glued back into a hollow shell |

Every mode exports real laser-ready sheets and comes with `--reconstruct`,
which rebuilds a 3D model from the exported sheets - so you can verify the
result on screen before spending cardboard. Each subsection below shows the
source model first and what the mode + `--reconstruct` make of it.

<a id="layering-mode---layer"></a>
### Layering mode (`--layer`)

![Layering: source model](docs/images/how-layering-before.png)

![Layering: reconstructed from the sheets](docs/images/how-layering-after.png)

Source: `tests/teardrop-lamp/teardrop-lamp.stl` - produced with
`--layer --thickness 5 --scale 0.6` and rebuilt with `--reconstruct`.

The model is cut into horizontal slices of cardboard; registration holes
align the stack while gluing, labels encode the layer order and are hidden
after assembly. The pipeline in detail:

1. **Load** – mesh via `trimesh` (STL/OBJ/PLY), warning for non-watertight models.
2. **Slice** – one cut per layer at the mid-plane (`z_min + (i + 0.5) * thickness`);
   the result is closed polygons with holes (e.g. through-openings).
3. **Kerf compensation** – optional: contours are buffered outwards by `kerf / 2`,
   keeping the outer dimensions correct after cutting.
4. **Nesting** – shelf packing (largest parts first, several rotation angles)
   plus a relocation pass: parts from crowded sheets are moved into free space
   on other sheets using exact contour-level placement, including the hollow
   interior of ring-shaped parts. Filling starts at the top edge of the sheet;
   if a part does not fit, the program aborts with a clear message. Several
   packing strategies (different part orderings and relocation settings) run
   in parallel worker processes (`--workers`, default: all cores minus 2,
   up to 8 strategies);
   the layout with the fewest sheets wins, and ties keep the default strategy
   so results stay reproducible.
5. **Registration holes** – the layers are drilled automatically (`--no-holes`
   turns this off) in one or more **segments**: solid rotationally symmetric bodies (circular,
   cavity-free cross sections) get a single dowel, everything else – including
   hollow rotationally symmetric bodies, where a single off-centre dowel would
   let the layers tilt out of the stacking plane – a pair of holes as far apart as
   possible. Each segment is carried by a contiguous run of layers; where the
   model changes too much (overhangs, narrowing tip), the next segment starts at
   the last drilled layer of the previous one – the **transition layer carries
   both hole sets**, so the new dowels anchor in the lower stack. The dowels
   never emerge on the visible surface: the first and last segments end one
   layer inside the outer faces, and every segment start rests on the material
   of the layer below – dowel ends stay buried in blind holes even where a
   layer overhangs the one beneath it, so the glued model's surface stays
   completely hole-free. The bottom/top layers are aligned by hand. The console
   prints every segment with its dowel length (segment height). Layers that no
   segment covers are reported and must be aligned by hand when gluing.
   `--hole-position` overrides the automatic placement with a fixed position.
   Parts may still be rotated on the sheet for a denser packing – during
   assembly each part is aligned by sliding it onto the dowels.
6. **Export** – DXF and SVG with a consistent color convention and Inkscape layers:
   **red = cut (`CUT`), blue = engrave/mark (`LABEL`)**, dimensions in mm.
   Labels are planned so they **disappear after assembly**: each label sits in
   the area that the neighbouring layer covers (fallback: anywhere on the
   contour, with a console note). The topmost layer's label goes to the hidden
   underside by default (`--top-label underside`): the layer is cut mirrored,
   its label text ends in ` u`, and it must be glued label-down.
   With `--layers` only the selected layers are exported (holes stay at the
   position computed from the full model, so re-cut parts fit the same dowels);
   with `--single-parts` each part becomes its own numbered file without a
   sheet, ready for scripted laser workflows.

<a id="interlocking-mode---interlock"></a>
### Interlocking mode (`--interlock`)

![Interlocking: source model](docs/images/how-interlocking-before.png)

![Interlocking: reconstructed from the sheets](docs/images/how-interlocking-after.png)

Source: `tests/teardrop-hollow/teardrop_hollow.stl` - produced with
`--interlock --thickness 5 --scale 0.6` and rebuilt with `--reconstruct`.

Two families of (usually vertical) plates weave together in staggered
half-depth slots that fill every crossing completely - the reconstruction
above shows the slot grid the model is cut into. Assembly needs no glue;
details and assembly instructions: [Interlock mode](#interlock-mode-slot-together-plates).

<a id="unfolding-mode---unfold"></a>
### Unfolding mode (`--unfold`)

![Unfolding: source model](docs/images/how-unfolding-before.png)

![Unfolding: reconstructed from the sheets](docs/images/how-unfolding-after.png)

Source: `tests/t-rex/t-rex.stl` (a 50 000-triangle scan) - produced with
`--unfold` (110 automatic overlap cuts keep the 111 nets below the
1.0 % self-overlap budget) and rebuilt with `--reconstruct`.

A low-poly mesh is cut open and unfolded into flat nets with
mountain/valley fold lines, glue tabs and numbered edges - papercraft
style. Score the fold lines, cut the nets, fold and glue: the result is
a hollow shell of the original shape. Details: [Unfold mode](#unfold-mode-papercraft-nets).

Papercraft works best with a few hundred faces (roughly 200-500):
larger, easier-to-cut parts, fewer fold lines and fewer numbered edges.
High-resolution scans should therefore be reduced first - with
`--reduce-to N` you simply name the face budget (e.g.
`--reduce-to 300`), or with `--reduce-faces PCT` a percentage (a
50 000-triangle scan lands in the 200-500 range with about 0.5 to 1 %).
Run it standalone first, look at the low-poly result, then cut the nets
from it in one go with `--unfold --reduce-to N` (the reduced mesh is
written next to the sheets).

<a id="installation"></a>
## Installation


A virtual environment is recommended (mandatory on Arch/EndeavourOS, since the
system Python is protected by PEP 668):

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

Then run `python slicer.py …` inside the activated environment. `pipx`-based
setups or conda work as well – do **not** use `--break-system-packages`.

`--reconstruct` needs a triangulation engine to extrude the contours into a
3D model: `mapbox-earcut` (primary) or `manifold3d` (fallback); both are in
`requirements.txt`.

The `ezdxf` dependency is only needed for DXF output/input: if you only
generate SVG sheets (or reconstruct from SVG files), the program runs
without it and reports how to install it if a DXF feature is used.

<a id="usage"></a>
## Usage

```bash
python3 slicer.py model.stl --thickness 2 --format dxf --output-dir out
```

Both output formats in one run:

```bash
python3 slicer.py model.stl --thickness 2 --format dxf svg --output-dir out
```

This creates files like `out/L20+48.dxf`, `out/L20+48.svg`,
`out/L19+35+76.dxf` … – one file pair per cardboard sheet, with the parts
already nested. The file name lists every layer on that sheet
(`L07.svg` = the sheet holding layer 7 only), so you can immediately see
which layers are cut on which sheet. Only for very full sheets, where
listing every layer would make the name too long for the file system, the
name falls back to first and last layer (e.g. `L13-L75.svg`).

With `--reconstruct` no input mesh is needed – the tool rebuilds a model
from previously exported SVG or DXF sheets (see [Verify by
reconstructing](#verify-by-reconstructing)).

<a id="important-parameters"></a>
### Important parameters

| Parameter | Meaning | Default |
|---|---|---|
| `--thickness` | Cardboard thickness = layer spacing in mm; in `--reconstruct` mode it is derived from the label z heights and only needs to be passed when the labels carry no z | `2.0` |
| `--format` | `dxf`, `svg` or both | `svg` |
| `--output-dir` | Output directory | `./out` |
| `--sheet-width` / `--sheet-height` | Sheet size in mm | `600 x 400` |
| `--margin` | Spacing between parts and to the sheet edge in mm | `5.0` |
| `--kerf` | Laser beam width in mm; contours are offset by half the beam width | `0.0` |
| `--scale` | Scale the model uniformly (factor) | – |
| `--height` | Scale the model to a target height in mm (alternative to `--scale`) | – |
| `--label` / `--no-label` | Write layer number + z height on every part | on |
| `--top-label` | Where the topmost layer's label goes: `underside` cuts the top layer mirrored so the label is engraved on the hidden underside (glue it label-down; both cardboard surfaces should look alike), `visible` keeps it readable after assembly, `none` omits it | `underside` |
| `--layers` | Only export these layers, e.g. `1,3,7-10` – for re-cutting single contours; the hole pattern is computed from the full run, so re-cut parts fit the same dowels | all |
| `--single-parts` | One numbered file per part (`001.svg`, `002.svg` …, tight viewBox, transparent background) instead of nested sheets | off |
| `--layer` | Run in layering mode explicitly (stacked horizontal layers); this is the default when neither `--interlock` nor `--unfold` is given; not combinable with `--interlock` or `--unfold` | off |
| `--interlock` | Interlock mode: cut the model into two families of weaving plates instead of stacked layers (see [Interlock mode](#interlock-mode-slot-together-plates)); not combinable with `--holes`, `--hole-position`, `--layers`, `--reconstruct` or `--top-label` values other than `underside` | off |
| `--interlock-angle` | Azimuth angle between the two plate families in degrees; 90 = classic cross | `90` |
| `--interlock-tilt` | Tilt of each plate family out of the vertical, e.g. `10,-15` | `0,0` |
| `--interlock-spacing` | Plane spacing per family in mm, e.g. `25` or `20,30` (two values = one per family) | `auto` |
| `--interlock-adaptive` | Adaptive plane spacing in auto mode: planes follow the surface curvature; `FACTOR` 0..1 blends towards the uniform grid | off (`FACTOR` 1 when given without value) |
| `--interlock-joints` | Crossing joint style: `half` = staggered half-depth slots that fill every crossing completely (default), `through` = classic through-slots that leave a small gap at each crossing | `half` |
| `--unfold` | Unfold mode: fold a low-poly mesh into a papercraft net with mountain/valley fold lines, glue tabs and numbered edges instead of slicing it into layers (see [Unfold mode](#unfold-mode-papercraft-nets)); not combinable with `--interlock` | off |
| `--unfold-no-merge` | `--unfold`: keep every triangle as its own facet instead of merging coplanar neighbours into larger pieces (exact reconstruction, many more fold lines) | off |
| `--unfold-no-nest` | `--unfold`: place the nets with the simple left-to-right shelf layout instead of the real nesting (debugging aid) | off |
| `--unfold-net-labels` | `--unfold`: print the net name (NET 01, NET 02, ...) inside every net; `inside` mirrors the text so it reads correctly when the folded model is viewed from the inside | outside |
| `--unfold-orient-marks` | `--unfold`: add an orientation mark (triangle plus the OUTSIDE word) to every net so the printed side is known to face outwards; `inside` mirrors the mark | outside |
| `--unfold-no-leader-lines` | `--unfold`: omit the leader lines that connect numbers printed outside their facet to their edge (sliver facets with no inward room); by default the thin engraved lines are drawn | off |
| `--unfold-max-overlap` | `--unfold`: max allowed net self-overlap in percent of each net's own area; fold edges are converted to extra cuts until every net stays below it (default: 1.0; 0 disables the extra cuts) | 1.0 |
| `--unfold-max-overlap-mm` | `--unfold`: absolute cap for the net self-overlap in mm^2; the effective budget per net is the smaller of the percentage and this cap, so huge nets cannot hide a large uncuttable double coverage (default: 0; every self-crossing is separated into distinct nets) | 0.0 |
| `--reduce-faces PCT` | Reduce the input mesh to PCT percent of its faces (low-poly conversion, e.g. 10 keeps one tenth of the triangles, flat regions are merged first) and write `INPUT-<pct>pct.stl` next to the input file unless `--model`/`--output-dir` redirect it; honours `--scale`/`--height`; watertightness is reported and a warning is printed when the reduction opens the surface (never enforced); standalone, or before `--unfold` to cut the nets from the low-poly model; not combinable with `--interlock` or `--reconstruct` | – |
| `--reduce-to N` | Same as `--reduce-faces`, but with an absolute target: reduce the mesh to at most N faces (e.g. 300 for a papercraft budget) and write `INPUT-<n>f.stl`; not combinable with `--reduce-faces` | – |
| `--reconstruct DIR` | Rebuild a 3D model from the exported SVG or DXF sheets in DIR (verification tool, see below); no input mesh is given. Stacked sheets are stacked by their labels, interlock sheets are detected automatically and rebuilt in the original frame. If a directory holds both formats, the SVG files are used and the DXF files are ignored with a note | – |
| `--model FILE` | Output file for `--reconstruct`; the format follows the extension: `.stl`, `.obj` or `.ply`; `--output-dir` moves it into the output directory | `<DIR>/reconstructed.stl` |
| `--holes` / `--no-holes` | Registration holes for alignment dowels (e.g. 4 mm wooden sticks); hole count (1 for solid rotationally symmetric bodies, otherwise 2) and positions are chosen automatically in segments that follow the model's overhangs | `on` |
| `--hole-diameter` | Diameter of the registration holes in mm (also used to detect the dowel holes when reconstructing) | `4.0` |
| `--hole-position` | Manual hole position(s) in model coordinates as `x,y` (two positions separated by `;`); negative coordinates need the `=` form, e.g. `--hole-position=-20,20`; overrides the automatic placement | – |
| `--cut-color` | Color of the cut contours (`#RRGGBB` or a name like `red`) | `red` |
| `--label-color` | Color of the labels (`#RRGGBB` or a name) | `blue` |
| `--workers` | Parallel worker processes for the nesting optimization; `0` = automatic (all cores minus 2, at least 1), `1` = sequential | `0` |
| `--lang` | Language for messages: `auto`, `en`, `de` | `auto` |
| `--version` | Show version and exact code state (git commit) and exit | – |

<a id="examples"></a>
### Examples

Cone from 2 mm cardboard, scaled to 150 mm height, with registration holes:

```bash
python3 slicer.py cone.stl --thickness 2 --height 150 --hole-diameter 4
```

Large model across multiple 900 × 600 mm sheets, without engraved labels:

```bash
python3 slicer.py model.obj --thickness 3 --sheet-width 900 --sheet-height 600 --no-label
```

With kerf compensation for a 0.2 mm laser beam and custom colors
(hex values in quotes, because `#` starts a shell comment):

```bash
python3 slicer.py model.ply --thickness 2 --kerf 0.2 --cut-color '#00FF00' --label-color orange
```

Re-cut a single damaged layer, as its own file (skips nesting entirely):

```bash
python3 slicer.py model.stl --thickness 5 --layers 12 --single-parts --format svg
```

Export every part as an individual numbered file for script-driven laser
automation (one file per part per format, transparent SVG background):

```bash
python3 slicer.py model.stl --thickness 5 --single-parts
```

Rebuild a 3D model from the exported sheets to verify the result (the
cardboard thickness is derived from the label heights):

```bash
python3 slicer.py --reconstruct out --model check.stl
```

Slot-together model from 4 mm cardboard, plate families at 60 degrees:

```bash
python3 slicer.py model.stl --thickness 4 --interlock --interlock-angle 60
```

Low-poly bunny as papercraft net, both formats:

```bash
python3 slicer.py tests/bunny-lowpoly/bunny-lowpoly.stl --unfold --format svg dxf --output-dir out_unfold
```

<a id="interlock-mode-slot-together-plates"></a>
## Interlock mode (slot-together plates)

![Interlock](docs/images/interlock.png)

With `--interlock` the model is not sliced into horizontal layers but cut
along **two families of parallel planes** (azimuth `--interlock-angle`
between them, each family can lean out of the vertical with
`--interlock-tilt`). Every plane produces a flat plate profile; where two
plates of different families cross and both have material there, both
receive a mating slot. At a right-angle crossing the slot is about
`thickness` wide; at oblique crossings the mating plate's footprint shears
through the plate, so the opening is wider (`thickness · (1 + |cos α|) /
sin α`, measured across the material) – which is why angles below 15
degrees are rejected. The plates then slide together into a
self-supporting weave – the classic slot-together system of dinosaur
puzzles and flat-pack furniture.

Two crossing joint styles exist (`--interlock-joints`):

- **`half` (default) – staggered half-depth slots**: family A cuts its
  slot only through the lower half of the crossing column, family B only
  through the upper half – both halves share the same split plane in the
  middle of the overlap of both plates' material. Each plate's solid web
  then fills the other plate's slot exactly: the crossing column is
  completely filled with flat face-to-face contact at the split plane –
  no empty gaps, no filler pieces, no glue. The plates are assembled
  staggered in height (see **Assembly** below).
- **`through` – classic through-slots**: both plates are cut through at
  every crossing (the classic cross-lap). Simple and symmetric, but a
  small t × t gap remains at every crossing.

How one crossing holds, seen from both directions (each plate stands
edge-on inside the other plate's slot – with half joints in the mate's
half of the column):

```
view along the A planes:              view along the B planes:
(A edge-on, B flat)                   (B edge-on, A flat)

 ________________________              ________________________
|           __           |            |           __           |
|          |  |          |            |          |  |          |
|          |  |          |            |          |  |          |
|__________|__|__________|            |__________|__|__________|
            ^ A stands                             ^ B stands
              in B's slot                           in A's slot
```

- **Plate tags replace layer labels**: every component is tagged `A01`,
  `A02b`, `B03` … (family + plane number, letter suffix for several
  components on one plane, e.g. the two walls of a hollow body). The tags
  are the labels on the sheet and steer the assembly – unlike stacked mode
  they stay visible on the finished model.
- **Assembly**: cut all plates, keep the A plates in place, then slide
  each B plate in **lowered by about half the crossing overlap** (along
  the crossing line – vertical at right angles) and lift it back to its
  final position; the staggered half-slots engage and every crossing is
  filled. Asymmetric parts may block one slide-in side – use the other.
  With `--interlock-joints through` no stagger is needed: slide the B
  plates one by one into the A plates, the order does not matter.
- **Plane spacing**: `--interlock-spacing auto` derives an even spacing from
  the model size that keeps the slots from merging; explicit values per
  family (`25` or `20,30`) override it. `--interlock-adaptive` redistributes
  the planes of both families along the surface curvature (blended towards
  the uniform grid by `FACTOR`).
- **Crossing gap (through joints only)**: because both plates of a
  crossing carry a full through-slot, a small t × t gap remains at every
  crossing – normal for single-material slot-together constructions;
  dowels or glue close it where it matters. `half` joints fill the
  crossing instead – only thin clearance and kerf gaps remain.
- Un-cuttable debris (tiny slivers between merged slot bands) is dropped
  automatically with a console note; every crossing is guaranteed to be
  slotted in both plates.

<a id="reconstructing-interlock-sheets"></a>
### Reconstructing interlock sheets

`--reconstruct DIR` also works on interlock exports – the tool detects the
interlock metadata in the sheets automatically and rebuilds the model in
its **original frame** (no re-orientation needed):

```bash
python3 slicer.py model.stl --thickness 4 --interlock
python3 slicer.py --reconstruct out --model check.stl
```

- The sheets carry everything the reconstruction needs: a global plan
  (material thickness, family angle and tilts, model centre) plus a per-plate
  record with its family, plane offset and exact sheet placement. No input
  mesh and no CLI parameters are required – the sheets alone are the single
  source of truth. `--thickness` still overrides the recorded value (a note
  shows both).
- Every plate is back-transformed onto its plane and extruded; the boolean
  union of all plates yields one watertight mesh. Through joints leave
  small gaps where the plates intersect, so the reconstructed volume is
  slightly smaller than the original – by design, not an error (half
  joints fill the crossings; only clearance and kerf remain).
- Works with SVG and DXF sheets alike and with `--single-parts` exports.

`tests/check_interlock_reconstruction.py MODEL` verifies the round trip
end to end: it recomputes the interlock plan independently, rebuilds the
expected model from it and checks that the reconstruction is watertight,
matches that model's volume and stays inside the original bounds. The
GitHub Actions workflow `.github/workflows/interlock-reconstruct.yml` runs
this for all `tests/` models, oblique angles, kerf, DXF and single parts.

<a id="verify-by-reconstructing"></a>
### Verify by reconstructing

The cut sheets contain every layer contour plus its label – enough information
to rebuild the model. `--reconstruct DIR` reads all `*.svg` files in a directory
(DXF files are used when the directory holds no SVGs), parses each part's cut
contour and its label (`L13 z=25.0mm`), extrudes it by `--thickness` and stacks
the result at its labelled z height:

```bash
python3 slicer.py --reconstruct out --model check.stl
```

- **Run the export with labels on** (default): parts without a readable label
  are skipped and reported. Layers without labels (e.g. a very narrow tip)
  are missing in the reconstruction.
- **`--thickness` is derived from the labels.** The z heights in the labels
  differ by one cardboard thickness, so the reconstruction takes the median of
  these differences – you only need `--thickness` when the labels carry no z
  height (e.g. the short fallback label).
- **Orientation is restored from the dowel holes.** Layers with two or more
  holes are placed exactly: a hole pair matching the previous layer fixes
  rotation and position, so the reconstruction reproduces the model up to one
  global rotation. Without registration holes the layer rotation can only be
  approximated from the contour overlap of neighbouring layers – the tool
  warns and the result may look twisted, while every cross-section stays
  correct. With the default holes on, every drilled layer is placed exactly;
  only `--no-holes` forces this approximation.
- **The mirrored top layer is un-mirrored.** With `--top-label underside` the
  top layer's label ends in ` u`; the reconstruction reflects that layer back,
  so the model matches the original mesh.
- The result is rotated as a whole so the footprint's principal axis lies
  horizontal, so it can be compared directly with the original model.
- The contours are kerf-compensated as exported: run the export with
  `--kerf 0` for a 1:1 comparison against the original mesh.

The console prints the number of reconstructed layers, missing layers and the
bounding box of the result.

<a id="verify-the-reconstruction-automatically"></a>
### Verify the reconstruction automatically

`tests/check_reconstruction.py ORIGINAL RECONSTRUCTED --thickness T` aligns the
reconstruction to the original mesh (rigid motion only - a mirrored
reconstruction is rejected) and verifies that the surface deviation of
area-weighted sample points stays within the layer staircase bound. It passes
when the reconstruction differs from the original by nothing but the staircase
(`--verbose` prints the distance percentiles). The GitHub Actions workflow
`.github/workflows/reconstruct.yml` runs exactly this on every push and pull
request for the models in `tests/`: slice (`--kerf 0 --holes`) →
`--reconstruct` → check.

<a id="color-convention-for-laser-software"></a>
### Color convention for laser software

Assignment is done via colors, so it works independently of the software:

| Color | Content | typical operation |
|---|---|---|
| Red (`#FF0000`, DXF color 1) | Cut contours and registration holes | Cut, full power |
| Blue (`#0000FF`, DXF color 5) | Layer labels | Engrave/mark, low power |

The colors can be changed via `--cut-color` / `--label-color` (DXF automatically
receives the closest indexed color). Labels are placed **inside the area that
the neighbouring layer covers** – above the registration holes wherever that
area fits the text – so they are hidden after assembly; if no such spot fits,
the label falls back to any free spot on the contour and a note is printed.
They are **adaptive**: if “L47 z=93.0mm” does not fit, the font is shrunk first,
then shortened to “L47” or just the number; if nothing fits, the part stays
unlabelled. Large parts keep the 4 mm font with full information. The topmost
layer's label is engraved on the hidden underside by default
(`--top-label underside`): the layer is cut mirrored (label text ends in ` u`)
and must be glued label-down – make sure both cardboard surfaces look alike.
`--top-label visible` keeps the label readable after assembly, `none` omits it.

The two registration holes of a segment are placed as far apart as possible so
that a stable material bridge remains between them.

#### Color values

Both parameters accept hex codes (`#RRGGBB`, hash optional) and simple names:
`red`, `blue`, `green`, `black`, `white`, `yellow`, `cyan`, `magenta`, `orange`.

**Caution (bash/zsh):** a leading hash starts a shell comment –
`--cut-color #00FF00` swallows the argument (“expected one argument”). Therefore
quote it or drop the hash:

```bash
python3 slicer.py tests/cone/cone.stl --thickness 2 --height 150 \
    --cut-color '#00FF00' --label-color orange    # correct
python3 slicer.py tests/cone/cone.stl --cut-color green --label-color orange  # also correct
python3 slicer.py tests/cone/cone.stl --cut-color #00FF00  # TRAP: bash comment
```

Pick two clearly separated colors for the assignment in the laser software
(e.g. green for cutting and orange for the engraving layer).

In LightBurn/RDWorks/Trotec & co. simply assign one operation to red and one to
blue. In Inkscape both additionally appear as layers “CUT (cut)” and
“LABEL (engrave)”; software without layer support only reads the colors. For text
engraving in the laser software, convert text to paths (*Object to Path*) if
needed.

<a id="unfold-mode-papercraft-nets"></a>
## Unfold mode (papercraft nets)

With `--unfold` a low-poly mesh is turned into a foldable 2D net
(papercraft / Pepakura style): coplanar neighbours are merged into
larger facets, the facets are unfolded into the plane with a minimal
set of cuts, fold lines are marked as **mountain** or **valley**, glue
tabs and matching edge numbers are added, and the nets are nested onto the
sheets. Tabs stay attached to their facet: the sheet is cut around each tab
and its fold base is scored as a red/blue fold line instead of being cut
through. When a glue pair has a tab, the pair number is engraved right on
the tab (Pepakura style) and only the partner edge carries the number;
tabless pairs mark both of their edges with the same number.
Each number is engraved inside its own facet near its edge, parallel
to it. Edge numbers all share one uniform size (1.75 mm) so a row of
edges never alternates between big and small digits, and every label
keeps the same visible gap to its cut line; on-tab numbers scale with
the tab. On sliver facets with no inward room
the number falls back just outside the facet and then prefers a spot
that stays clear of fold lines and neighbouring facets.

![Unfold](docs/images/unfold.png)

```bash
python3 slicer.py tests/bunny-lowpoly/bunny-lowpoly.stl --unfold --format svg dxf --output-dir out_unfold
```

The SVG groups the output into the real layers `UNFOLD_CUT`, `UNFOLD_TAB`,
`UNFOLD_FOLD_MTN`, `UNFOLD_FOLD_VAL` and `UNFOLD_TEXT` (visible/hideable in
Inkscape), so the laser software
can assign different powers (cut through / score the folds) - in DXF the
same layers appear by the same names. Caveat for the
`inside` modes: mirrored DXF text uses a negative TEXT width factor,
which AutoCAD/ODA viewers honour but not every lightweight viewer
does – check your tool or fall back to `outside`.

Low-poly means watertight meshes with a few hundred to a few thousand
faces: the parts are cut, the folds are scored and the numbered edges
are glued together. Strongly curved surfaces (tubes, spheres) cannot
flatten without the net overlapping itself – by default the slicer
resolves that automatically: fold edges are converted into extra cuts
until every net stays below its budget - the smaller of
`--unfold-max-overlap` (1 % of the net's own area) and the absolute
cap `--unfold-max-overlap-mm` (0 mm^2 by default: every
self-crossing is separated into distinct nets, so no doubled-back
boundary lines or too-small tabs remain; raise it to tolerate small
overlaps on huge nets), so a huge net cannot hide a
large uncuttable double coverage (`0` as the percentage disables the
extra cuts). Manual override of the automatic
cut selection is planned (`--unfold-cuts FILE`).

The nets are packed with the real nesting engine (the same 8-strategy
packer the layering mode uses), so they keep a real cutting gap and
spill onto more sheets instead of overlapping. Net footprints carry no
holes, so a net is never packed inside another net's opening.
`--unfold-no-nest` falls
back to the simple left-to-right shelf layout (debugging aid). For
papercraft, aim for 200-500 faces and reduce first with
`--reduce-faces` (see above) - strongly curved scans unfold much more
cleanly at that resolution.

Every net carries its name (`NET 01`, ...) plus an orientation mark
(triangle and the word OUTSIDE) inside its largest facet, so the nets
stay identifiable on the sheet and the printed side is unambiguous
after folding. Both are configurable independently with
`--unfold-net-labels` / `--unfold-orient-marks` (`outside` = readable
on the sheet, `inside` = mirrored so it reads correctly when the folded
model is viewed from the inside - keeps the outside clean,
`none` = off). The tag never crosses a cut or fold line and is skipped
when no facet offers room.

All annotations share one placement pass: the tag block is placed
first, then the edge numbers greedily from the longest edge, all
against a single collision registry - annotations can never overlap
each other. The font shrinks in steps but never below 1.5 mm (the
readability floor for lasered cardboard). Numbers that find no inward
room move outside their facet and get a thin engraved leader line back
to their edge (`--unfold-no-leader-lines` omits the lines); a number
that has no clear spot anywhere is left off the sheet entirely - its
glue pair still appears in the assembly guide. Every edge number also
keeps a 0.2 mm clearance from all glue tab outlines (a number printed
across a tab would be severed by the tab's cut). Numbers belonging to a
tabbed glue pair are engraved directly on the tab with a kerf-safe
margin, shrinking down to a 1.0 mm floor there (edge labels keep the
1.5 mm floor - on the tab the digits travel with their partner, so a
smaller glyph stays unambiguous); they only fall back to the partner
edge when even that leaves no room on the tab.

![Net tag with orientation mark](docs/images/unfold-tag.png)

<a id="assembly-guide"></a>
### Assembly guide

Next to the sheets the unfold mode always writes `unfold-guide.svg` - a
printable A4-width assembly guide with a thumbnail of every net and the
list of glue edge pairs. The number on a tab glues onto the edge with
the same number (tabless pairs: the same number marks both edges), so
`7 · NET 02 ↔ NET 05` in the list means: glue tab 7 on one of the two
nets onto the edge numbered 7 on the other net. The page height grows with the number of nets and pairs, so a
browser or Inkscape prints it at 100 % scale over multiple pages if
needed.

<a id="layers-and-colors-for-the-laser"></a>
### Layers and colors for the laser

Both SVG and DXF export use the same five named layers, so software that works
with layers (Inkscape, RDWorks, ...) and software that assigns operations by
color (LightBurn & co.) see the same structure:

| Layer | Content | Typical operation |
|---|---|---|
| `UNFOLD_CUT` (black) | net outlines and holes (fold edges and tab bases stay uncut - folds are scored instead; hair-thin degenerate facets keep only the outline parts that hug a fold, a tab base or a regular neighbour - their free outline, e.g. a degenerated hole rim, stays cut so outlines remain closed) | Cut, full power |
| `UNFOLD_TAB` (grey `#888888`) | glue tabs (cut around them - they stay attached at their scored fold base) | Cut, full power |
| `UNFOLD_FOLD_MTN` (red `#cc0000`) | mountain folds | Score, low power |
| `UNFOLD_FOLD_VAL` (blue `#0066cc`) | valley folds | Score, low power (or skip and crease by hand) |
| `UNFOLD_TEXT` (grey `#555555`) | edge numbers, net names, orientation marks | Engrave, low power |

In practice you only need **three** power settings (cut / score / engrave):
assign the same operation to `UNFOLD_CUT` + `UNFOLD_TAB` and to
`UNFOLD_FOLD_MTN` + `UNFOLD_FOLD_VAL`. The tabs and fold lines are separate
layers anyway, so you can still treat them differently (e.g. leave the valley
folds unscored and crease them by hand, or turn a layer off to cut test
pieces). Every tab fold base is drawn on the mountain/valley fold layers,
so the tabs come out attached and fold there. In the SVG the groups are real layers (visible/hideable in Inkscape);
in the DXF they are DXF layers. Numbers and tags share one grey, so
color-based software gets exactly one engraving layer for all text.

Realistic material beyond the synthetic meshes: `tests/met-*` holds
three photogrammetry scans published by The Metropolitan Museum of Art
under CC0 (a Sasanian elephant chessman, a voussoir, Carpeaux's Ugolino
statue; 100 000 faces each, with the usual scan artifacts). The
watertight elephant runs through the whole pipeline
(`--reduce-to 400 --unfold`, then `--reconstruct`); the two
non-watertight scans are refused with a clean message, because unfold
needs a manifold mesh - repair such scans first (e.g. Blender's
3D-Print Toolbox or "Make Manifold") before unfolding them.

<a id="verify-by-folding-back"></a>
### Verify by folding back

Like the other two modes, unfold writes reconstruction metadata
(`unfold-meta.json` next to the sheets). `--reconstruct` folds the nets
back along the fold graph – each facet frame is rebuilt from the shared
3D edge and the stored facet normal, so the result is an independent
check that the unfolding preserved the geometry:

```bash
python3 slicer.py --reconstruct out_unfold      # writes reconstructed.stl
```

Merged facets can bow slightly off their fitted plane on curved
surfaces, and the fold-back integrates that bow (about 1.5 mm drift on
`tests/teardrop-hollow`). `--unfold-no-merge` keeps every triangle as
its own facet and reconstructs exactly – at the price of many more fold
lines.

<a id="cutting-notes"></a>
## Cutting notes

- **Labels**: engrave or cut with low power (treat the blue layer/group as its own
  layer with low power in the laser software).
- **Registration holes** are only cut in layers where they fit completely; the
  rest is aligned using the holed layers and glued. For very slender models
  (narrow tip) a smaller `--hole-diameter` helps.
- The layer shape is the cross-section at the **middle** of each cardboard
  thickness; on strongly sloped surfaces each layer has a small staircase
  deviation (± thickness/2 · tan α).
- Models should be **watertight** (“Make Manifold” / “3D-Print Toolbox” in Blender
  or `trimesh.repair`), otherwise contours may be missing.

<a id="translations-i18n"></a>
## Translations (i18n)

Messages use gettext. The source language is English; the German catalog lives in
`locale/de/LC_MESSAGES/cardboard_slicer.po` (plus the compiled `.mo`). The
language is picked automatically from the environment (`LANGUAGE`/`LC_ALL`/`LANG`)
or forced with `--lang en|de`. After editing the `.po` file, recompile the
catalog with:

```bash
msgfmt -o locale/de/LC_MESSAGES/cardboard_slicer.mo locale/de/LC_MESSAGES/cardboard_slicer.po
```

<a id="tests"></a>
## Tests

```bash
python3 tests/cone/make_test_models.py   # creates tests/cone/cone.stl/.obj/.ply and tests/sphere.stl
python3 slicer.py tests/cone/cone.stl --thickness 10 --output-dir out
python3 slicer.py --reconstruct out --model check.stl  # rebuilds the model from the sheets
python3 tests/check_readme_sync.py       # checks that README.md and README-de.md stay in sync
python3 tests/check_interlock.py tests/cube/cube.stl --thickness 4   # audits an interlock export against a recomputed plan
python3 tests/check_interlock_reconstruction.py tests/cube/cube.stl --thickness 4   # round trip: interlock export -> --reconstruct -> geometry check
python3 tests/check_unfold.py tests/t-rex-blocky/t-rex-blocky.stl   # unfold audit + fold-back via --reconstruct
```

The cone discs must shrink linearly by ~3 mm radius per layer (r=30, h=100, t=10).

`tests/teardrop-lamp/` (solid teardrop prototype) and `tests/teardrop-hollow/`
(hollow droplet lying on its side) hold real-world stress-test models for
packing quality, nesting speed and registration-hole placement; see the
README in each directory. `tests/bunny-lowpoly/` is a real 402-face scan
of a bunny for the unfold mode, and `tests/t-rex/` is a real scanned
low-poly T-Rex (50 000 triangles) as a heavy unfold benchmark.
`tests/met-*` are three 100 000-face photogrammetry scans of The
Metropolitan Museum of Art (CC0) with realistic scan artifacts;
`python3 tests/check_realistic.py` runs the full reduce/unfold/
reconstruct pipeline on them (locally - needs fast-simplification).
`python3 tests/make_test_models.py` generates the synthetic models
including `tests/t-rex-blocky/`, a blocky 364-face T-Rex that stays
fast enough for day-to-day unfold checks.
