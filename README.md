# eclipse_align

Re-centres a solar-eclipse image sequence from a Vaonis Vespera II and exports
16:9 frames ready to import into Premiere Pro (or any editor) as an image
sequence.

The Vespera tracks the Sun well but not perfectly. Over an eclipse the disc
wanders around the frame — 648 px horizontally and 546 px vertically in the
sequence this was built on, plus a couple of hefty knocks when the solar filter
came off for totality. Played back raw, the Sun jitters and slides. This tool
measures where the Sun actually is in every frame and re-frames each one so it
sits dead centre.

Validated on a complete 4145-frame eclipse. Frame-to-frame image shift dropped
from **2.02 px to 0.33 px**, and the Sun's fitted radius came out consistent to
**±0.93 px** across 3925 independently measured frames.

---

## Quick start on Windows

Written for someone who has never used Python. Roughly 15 minutes.

### 1. Install Python

Download the Windows installer from **[python.org/downloads](https://www.python.org/downloads/)**
and run it.

> **On the first screen, tick "Add python.exe to PATH" before clicking Install.**
> This is the single most common thing to get wrong. If you miss it, Windows
> won't know what "python" means later.

Then click *Install Now* and let it finish.

### 2. Download the code

On the GitHub page, click the green **Code** button → **Download ZIP**.

Right-click the downloaded ZIP → **Extract All…** → choose somewhere easy like
`C:\eclipse_align`. You should end up with `C:\eclipse_align\eclipse_align.py`.

*(If you already use git: `git clone https://github.com/YOUR-USERNAME/Eclipse_Tracker_Public.git`)*

### 3. Open a terminal in that folder

Open the folder in File Explorer, then click the address bar at the top, type
`powershell` and press Enter. A blue window opens, already pointed at the folder.

Check Python is working:

```bash
python --version
```

You should see something like `Python 3.12.0`. If instead you get an error, jump
to [Troubleshooting](#troubleshooting).

### 4. Install the two libraries it needs

```bash
pip install -r requirements.txt
```

This downloads NumPy and OpenCV — about 100 MB, one minute or so. You only ever
do this once.

### 5. Measure your images

Put all the frames from one session in a single folder. Then, replacing the path
with your own:

```bash
python eclipse_align.py -i "D:\Eclipse\raw" -o "D:\Eclipse\aligned" --detect-only
```

> **Keep the quotes around the paths.** Without them, any folder name containing
> a space (like `Test Images`) will fail.

This reads every frame and works out where the Sun is, but writes no images yet.
It takes roughly **0.2 seconds per frame** — about 3 minutes for 1000 frames.

You'll get a report like this:

```
1022 source frames in D:\Eclipse\raw
  totality 18:29:06-18:30:10; testing 106 neighbouring frames against the lunar limb
  refraction model  : flattening 0.2% -> 6.2%; re-fitted 995 frames with it
  source frame        : 3856 x 2180
  trusted detections  : 994/1022   (totality 52, blank/unusable 24)
  solar radius        : 396.2 px  (diameter 792 px)
  centre wander       : x 1590..2237 (647 px), y 735..1281 (547 px)
  crop window         : 2612 x 1469 px  -> output 3840 x 2160  (scale 1.470x)
  Sun fills           : 54% of frame height
```

Two lines are worth a look before you commit to a render:

- **trusted detections** — how many frames it could measure. A handful of
  failures is normal (the camera blanks some exposures around totality).
- **crop window** — how much of the sensor survives. This is limited by the
  worst-pointed frame in the whole set, so one bad frame can shrink it. See
  [Framing](#framing) if it looks small.

### 6. Render the frames

Same command, minus `--detect-only`, plus `--centres` so it reuses the
measurements instead of redoing them:

```bash
python eclipse_align.py -i "D:\Eclipse\raw" -o "D:\Eclipse\aligned" --centres "D:\Eclipse\aligned\centres.csv"
```

Another ~0.2 s per frame. Budget **220 MB of disk per 1000 frames** at 4K.

### 7. Import into Premiere Pro

**File → Import**, select **`eclipse_00001.jpg`**, tick **Image Sequence**, open.

Premiere pulls in the whole numbered run as one clip. It'll arrive at your
project's default frame rate; right-click the clip → *Modify → Interpret
Footage* to set it to whatever you want (30 fps over 994 frames gives about a
33-second movie).

---

## Will this work on my images?

**Yes, if they're solar frames from a Vespera II, straight out of the telescope.**
That is what it was built and validated on.

Nothing is hardcoded to one particular eclipse. Every quantity it needs is
measured from your own images at runtime: the size of the solar disc, the
refraction flattening, when totality starts and ends, which exposures are
unusable, and how much of the sensor it can safely keep.

| Situation | Expected to work? |
| --- | --- |
| Any Vespera II solar session, total eclipse | Yes — validated |
| Partial eclipse only, no totality | Yes — the totality stage is skipped automatically when none is found |
| Sunspot / transit timelapse, no eclipse at all | Yes — a full disc is just the easy case |
| A session split across several folders | Yes, but run each folder separately |
| Frames renamed or re-exported | Works, with a warning — see below |
| Other Vaonis models (Vespera Pro, Passenger, Stellina) | Probably, but untested — the method makes no assumption about sensor size |
| **Annular eclipse** | **Untested, and probably mislabelled.** The ring phase looks like totality to the detector, so it would centre on the Moon rather than the Sun. Those are nearly the same point at maximum, so output may still look fine — but I have not tried it |
| Mixed image sizes in one folder | Refused, with a clear message. Split them up |
| Lunar eclipses, star fields, deep sky | No. This finds a bright disc with a sharp limb |

Two things to keep in mind:

**Keep the original filenames.** The Vespera names frames
`2026-08-12_18-29-06_5948.jpeg`. The tool reads the timestamp to reason about
gaps, the totality window and smoothing. Renamed files still work — it falls back
to assuming one second per frame and prints a warning — but the timing-based
steps get less accurate.

**One physical assumption.** The tool models the Sun as a slightly squashed
ellipse (near the horizon, refraction flattens it — 6.2% by the end of the test
sequence) and assumes the squash runs straight down the sensor's columns. That's
a property of alt-az mounts like the Vespera: the field rotates, but the zenith
direction stays put on the sensor. I measured this on the test data and it holds
to within about 6°. It would *not* hold for an equatorially-mounted scope or for
frames someone had rotated in post.

---

## Framing

By default the tool picks the largest 16:9 window that never runs off the sensor
on any frame, then scales it to 3840×2160. On the test set that gave a 2612×1469
crop with the Sun filling 54% of the frame height.

Because that window is set by the *worst*-pointed frame, one bad frame can cost
you field of view for the whole movie. The report names the culprit
(`field of view limited by ...`). Two ways out, neither of which needs
re-measuring:

```bash
# let the worst 1% of frames run off the edge (black corners on those only)
--cover 99

# or just set the framing yourself: frame height = 2.5 solar diameters
--fov 2.5
```

Add `--centres path\to\centres.csv --overwrite` to re-render with new framing in
seconds rather than re-measuring the whole set.

---

## Options

```bash
--detect-only              # measure and write centres.csv, render nothing
--centres <file>           # reuse measurements, skip re-measuring
--fov 3                    # frame height = 3 solar diameters (smaller = bigger Sun)
--out-size 1920x1080       # default 3840x2160
--cover 99                 # let the worst 1% run off the edge to gain field of view
--margin 0.9               # shrink the automatic crop by 10%
--smooth 0                 # lock every frame individually, no temporal smoothing
--step-px 12               # centre jump treated as a mount knock, not drift
--keep-blank               # render the blank/unmeasurable frames too
--overlay                  # write check frames with the fitted limb drawn on
--ext .png                 # lossless output instead of JPEG
--overwrite                # clear a previous run's frames from the output folder
--jobs 8                   # CPU cores to use (defaults to all but one)
```

Rendering into a folder that already holds frames from an earlier run is refused
unless you pass `--overwrite`. Stale frames beyond the ones being written would
survive and Premiere would import them as part of the movie, with nothing on
screen to show it.

Run `python eclipse_align.py --help` for the full list.

### Output files

| file | what it holds |
| --- | --- |
| `eclipse_00001.jpg` … | the aligned frames, numbered consecutively with no gaps |
| `centres.csv` | the measurement for every source frame: fitted centre, limb radius, arc covered, fit residual, whether it was trusted |
| `manifest.csv` | which source frame became which output frame |
| `overlay/` | with `--overlay`, check images with the fitted limb drawn on |

---

## How it works

### Why not just use a centroid

As the Moon eats into the Sun, the bright region's centre of mass slides away
from the Sun's real centre — so a centroid-aligned movie lurches sideways
exactly as the eclipse deepens. This fits the **solar limb** instead:

1. **Coarse pass** at ¼ scale. Threshold, take the largest blob, keep only
   contour points on its convex hull. The Moon's bite is concave, so this
   discards the lunar limb and leaves a clean arc of solar limb.
2. **Refine at full resolution.** Cast rays outward, only into the angular
   sectors the coarse pass proved contain solar limb, and take the sub-pixel
   radius of steepest brightness fall-off. That's an edge locator, not a
   brightness threshold, so it doesn't care that the camera re-exposed between
   frames — and exposure varied wildly, from peak values of 255 down to 10.
3. **Fit an axis-aligned ellipse, not a circle.** Near the horizon differential
   refraction squashes the disc by several percent, and forcing a circle onto a
   flattened *arc* drags the fitted centre sideways by 10–15 px. Long-arc frames
   measure the flattening, that measurement is smoothed across the sequence, and
   then held fixed while re-fitting every frame — which is what keeps a thin
   crescent's short arc well conditioned. On a synthetic 160° arc with 6%
   flattening, a circle fit misses the centre by 31 px; this recovers it to
   0.1 px.

### Totality

Well-exposed frames show a corona ring closed around the dark lunar disc, found
as a hole. Short-exposure frames show only an arc of inner corona and are
re-measured against the lunar limb. The arbiter is the solar fit itself: with no
photosphere showing there is nothing for it to lock onto, so a solar fit landing
on an absurd radius is the signature of totality.

### Smoothing

`--smooth` defaults to `auto`. Per-frame locking is right when the limb is clean,
because the mount genuinely twitches between frames and smoothing would put that
twitch back — forcing smoothing on the mid-sequence made it *worse*, 0.09 px to
0.29 px. But in the last ten minutes the Sun is low and the limb boils, so the
fit chases distortion the image itself doesn't have. The fit residual tells the
two apart, and smoothing is blended in only where it says the limb is unreliable.

Smoothing is also **segment-aware**. When the mount gets knocked the centre steps
by tens of pixels between one frame and the next, against a normal drift of one
or two. Averaging across such a step drags the Sun back towards where it used to
be and takes several frames to catch up — worse than not smoothing at all. The
track is split into segments at those steps (`--step-px`, default 12 px, chosen
because measured drift sits below 5 px at the 95th percentile while real knocks
are 35 px and up) and a smoothing window never spans two of them.

---

## Results on the reference sequence

4145 frames at 3856×2180, 17:15:03 to 19:03:40 — one complete total eclipse from
before first contact to after fourth.

| | |
| --- | --- |
| Frames measured | 4145 |
| Rendered | 3976 (113 blank exposures, 56 others unmeasurable) |
| Totality frames | 48 |
| Fitted solar semi-major axis | **396.21 ± 0.93 px** over 3925 frames |
| Fitted lunar semi-major axis | 407.67 ± 2.71 px over 48 frames |
| Median fit residual | 0.45 px |
| Refraction flattening measured | 0.16 % → 7.09 % |
| Centre wander corrected | 648 px horizontally, 546 px vertically |
| Frame-to-frame shift, early partial | 2.02 px → **0.33 px** |
| Frame-to-frame shift, late partial | 1.01 px → **0.49 px** |
| Frame-to-frame shift, low altitude | 0.56 px → **0.90 px**\* |

The Sun's angular size doesn't change over an hour and three quarters, so the
**±0.93 px** spread in the independently-fitted radius *is* the measurement
error — sub-pixel, on a disc 792 px across. The shift figures come from phase
correlation between consecutive frames, an independent check that doesn't use
the limb fitter at all.

\* In the last few minutes the Sun is low, the limb boils, and the source frames
are already fairly still — so there is little jitter left to remove and the
measurement itself gets noisier. Worst-case jolt in that stretch is 8.4 px out of
3840, at a frame where the mount was physically knocked.

169 frames were dropped: exposures the camera blanked entirely, plus a few where
the mount was knocked hundreds of pixels between usable neighbours so no centre
could be interpolated honestly. `--keep-blank` keeps them.

---

## Known limits

- **No field rotation correction.** The Vespera II is alt-az with no derotator,
  so the crescent slowly rotates over the sequence. Frames are translated only.
  Correcting it properly needs ephemeris data to separate real Sun–Moon motion
  from field rotation.
- **No exposure matching.** Brightness jumps between frames as the camera
  re-exposed, most visibly around the filter change at totality.
- **Annular eclipses are untested** — see the compatibility table above.

---

## Troubleshooting

**`python: The term 'python' is not recognized...`**
Python isn't on your PATH. Easiest fix: try `py` instead of `python` in every
command (`py eclipse_align.py -i ...`). The `py` launcher is installed
regardless. Otherwise reinstall Python and tick *Add python.exe to PATH*.

**`pip: The term 'pip' is not recognized...`**
Use `python -m pip install -r requirements.txt` instead.

**`No such file or directory` or `No images found`**
Almost always a path with a space in it that isn't quoted. Wrap every path in
double quotes. You can also drag a folder from File Explorer straight into the
terminal to paste its full path.

**`ModuleNotFoundError: No module named 'cv2'`**
Step 4 didn't complete. Run `python -m pip install -r requirements.txt` again and
watch for errors.

**It found far fewer frames than I have**
Check the file extension. It looks for `.jpg .jpeg .png .tif .tiff`. Vespera
files are `.jpeg`.

**The crop window is much smaller than my sensor**
One badly-pointed frame is constraining it. See [Framing](#framing).

**Premiere imported more frames than I rendered**
Old frames from a previous run were left in the folder. Delete the output folder
and re-render, or use `--overwrite`.

---

## Requirements

- Windows, macOS or Linux
- Python 3.9 or newer (tested on 3.12)
- `numpy` and `opencv-python` — `pip install -r requirements.txt`
- Roughly 220 MB of disk per 1000 output frames at 4K

---

## Licence

[PolyForm Noncommercial License 1.0.0](LICENSE.md) — copyright 2026 Rick Thomas.

**Free for personal and noncommercial use.** That explicitly covers hobby
projects, amateur astronomy, personal study, private entertainment, research and
experiment, and use by educational institutions, charities, public research
bodies and government organisations. Point a telescope at the sky, run this on
the results, publish the movie — all fine.

Selling it, or using it as part of a commercial product or service, needs
permission. Ask me.

You may modify it and share your changes, as long as recipients also get these
terms and the `Required Notice:` line.

*Note for contributors: this is a source-available licence, not an
OSI-approved open-source one.*
