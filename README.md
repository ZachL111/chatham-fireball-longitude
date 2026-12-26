# The longitude of the 28 November 2014 fireball from infrasound

**Zachary J. Lewis** | Independent researcher

[zachthinksmedia@gmail.com](mailto:zachthinksmedia@gmail.com) | December 2026

[Read the paper](chatham-fireball-longitude.pdf) | [LaTeX source](chatham-fireball-longitude.tex) | [Verifier](verify.py) | [Data](data/README.md)

## Result

NASA's public [fireball list](https://cneos.jpl.nasa.gov/fireballs/) places the
event of 28 November 2014, 11:47:18 UT, with an energy of 1.7 kt (kilotons of
TNT), at 46.1 S, 172.7 E, off Otago, New Zealand. Until June 2025 the same entry
read 45.8 S, 172.7 W, a point 1131 km further east, beyond the Chatham Islands.
Infrasound, which is sound below the range of hearing, was recorded at five
stations. It fits the former position, and four of the five stations contradict
the present one. The letter E in the present entry is very probably an error for
W.

| | Observed or usual | Former position | Present position |
|---|---:|---:|---:|
| Bearing at the Chatham Islands (degrees) | 111 and 130 | 126 | 250 |
| Bearing at Windless Bight, Antarctica (degrees) | 22 to 27 and 337 | 26 | 7 |
| Mean speed to the Chatham Islands (km/s) | 0.22 to 0.33 | 0.31 to 0.33 | 0.75 to 0.80 |
| Mean speed to Hobart (km/s) | 0.22 to 0.33 | 0.32 | 0.20 to 0.21 |

The usual speeds are those of 36 published detections of other fireballs at the
same stations, whose bearings miss the expected ones by at most 15 degrees. The
position that the International Data Centre of the Comprehensive
Nuclear-Test-Ban Treaty Organization computed from the sound alone lies 96 km
from the former and 1213 km from the present one. All readings of this event
come from the same five recordings. One published bearing, 337 degrees at
Windless Bight, fits neither position, and a search of the raw recording found
no sound from that direction. The data do not decide between the latitudes 45.8
S and 46.1 S.

## Files

| File | Contents |
|---|---|
| [chatham-fireball-longitude.pdf](chatham-fireball-longitude.pdf), [chatham-fireball-longitude.tex](chatham-fireball-longitude.tex) | The paper and its source |
| [verify.py](verify.py), [verification.txt](verification.txt) | Program that recomputes the numbers in the paper, and its recorded output |
| [requirements.txt](requirements.txt) | The packages that the program needs |
| [data/](data/README.md) | Copies of the list, infrasound readings and recordings, seismograms and the counts for other days and nights, with sources and terms |
| [figures/](figures) | The figure of the paper |
| [SHA256SUMS](SHA256SUMS) | File hashes for this copy |

## Reading the argument

1. **Section 2.** The entry in four copies of the list, and the two other
   entries whose hemisphere the same revision changed correctly.
2. **Section 3.** Published infrasound readings from five stations, the source
   position computed from them, and the raw recordings from Antarctica and
   Australia searched in all directions.
3. **Section 4.** Ground motion on the Chatham Islands and the South Island at
   the times when sound from the two positions was due.
4. **Section 5.** Why the latitude and the exact point remain open.

## Reproduction

Run the following with Python 3.9 or later.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -I -B verify.py
```

The program checks 57 statements of the paper against the files in `data/` and
takes a few seconds. The expected output is in
[verification.txt](verification.txt). With the option `--figures` the program
also redraws the figure. To rebuild the PDF, use Tectonic or two passes of
pdfLaTeX.

```sh
tectonic chatham-fireball-longitude.tex
```

## Status and disclosure

This is an unrefereed preprint and has not undergone human peer review. The
verifier covers the arithmetic and the stated comparisons. It does not vouch for
the source data. Section 6 of the paper lists what the verifier leaves out. The
recordings of three of the five infrasound stations are not public and were not
seen.

Zachary J. Lewis is the sole author. The author credits **Claude Opus 5.6** and
**Claude Fable 5.2** (Anthropic) as AI research assistants. AI tools helped find
the discrepancy, write the analysis code and prepare the manuscript.

The [MIT licence](LICENSE) covers the code and the text. The files in `data/`
keep the terms of their providers, given in [data/README.md](data/README.md).
