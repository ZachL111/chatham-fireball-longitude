# Data

All files were downloaded on 24 December 2026 and need no login. The copies of
the CNEOS list are unchanged. The recordings (`.mseed`) are cut to the hours
used, and no value in them was changed. The tables were extracted from the named
sources.

| File | Content | Source |
|---|---|---|
| `cneos_2017-01-15.json`, `cneos_2025-05-28.json`, `cneos_2025-06-29.json` | Fireball list in earlier versions | Internet Archive copies of the data service behind the [CNEOS fireball list](https://cneos.jpl.nasa.gov/fireballs/), NASA/JPL, saved on 15 January 2017, 11:59:06 UT, 28 May 2025, 16:21:17 UT, and 29 June 2025, 07:02:09 UT |
| `cneos_2026-12-24.json` | Fireball list on 24 December 2026 | [CNEOS](https://cneos.jpl.nasa.gov/fireballs/), NASA/JPL |
| `revised_entries.csv` | Six entries changed in June 2025 that were compared with an independent record: old value, new value and the value of the record. Longitudes are positive to the east | computed from lightning mapper files of [NOAA GOES](https://registry.opendata.aws/noaa-goes) and from recordings of Australian Seismometers in Schools, network S1, [doi:10.7914/SN/S1](https://doi.org/10.7914/SN/S1); the position of 2014 is that of `idc_solution.json` |
| `cneos_report_2014-332.txt` | Light-curve report of the event | [CNEOS](https://cneos.jpl.nasa.gov/fireballs/lc/2014.332.114718.txt), NASA/JPL |
| `infrasound_idc.csv` | Arrival times, bearings and signal-to-noise ratios of the International Data Centre, with distance and azimuth from its solution | [ISC Bulletin](https://www.isc.ac.uk/iscbulletin/), event 606622964 |
| `idc_solution.json` | Position and error ellipse of the International Data Centre | same |
| `infrasound_gi_brown.csv` | Five detections of this event and one of the fireball of 29 December 2004 | quoted from Tables S1 and S2 of N. Gi and P. Brown (2017), [doi:10.1016/j.pss.2017.04.021](https://doi.org/10.1016/j.pss.2017.04.021); the detection of 2004 is by T. A. Ens et al. (2012), [doi:10.1016/j.jastp.2012.01.018](https://doi.org/10.1016/j.jastp.2012.01.018) |
| `comparison_detections.csv` | Mean speed of the sound and error of the bearing in the 36 other detections at the same stations | computed from the same tables; 22 of the detections are by Gi and Brown, 14 by Ens et al. |
| `i55us_2014-11-28.mseed`, `i55us_sensors.txt` | Infrasound array at Windless Bight, Antarctica: pressure and sensor positions | [EarthScope](https://service.earthscope.org/), network IM |
| `i07au_2014-11-28.mseed`, `i07au_sensors.txt` | Infrasound array at Warramunga, Australia: pressure and sensor positions | same |
| `array_control_days.csv` | Strongest beam on 125 other days at Windless Bight (minutes 150 to 260 after 11:47:18 UT) and on 105 other days at Warramunga (minutes 260 to 375) | computed from the same archive |
| `ctz_2014-11-28.mseed` | Vertical ground motion at CTZ, Chatham Islands | [GeoNet](https://www.geonet.org.nz/) |
| `mqz_`, `odz_`, `opz_`, `syz_` and `tuz_2014-11-28.mseed` | The same at five stations on the South Island | same |
| `ctz_control_nights.csv` | Strongest ground motion at CTZ on 599 other nights, 18.9 to 24.5 minutes after 11:47:18 UT | computed from the same archive |
| `earthquakes.csv` | Earthquakes from 08:30 to 12:20 UT: magnitude 2.5 and above worldwide, any magnitude in New Zealand | [USGS](https://earthquake.usgs.gov/) and [GeoNet](https://www.geonet.org.nz/) |
| `coastline.npz` | Coastlines for the map | [Natural Earth](https://www.naturalearthdata.com/), public domain |

Between 2 and 8 Hz the three strongest pulses at OPZ fall at 22.1, 22.3 and 24.5
minutes after the flash. They last less than a second, recur at other times and
do not appear at the other stations.

## Details of the measurements

These steps are not all in the paper, but they affect the numbers.

**Arrays (Section 3.3).** The windows of 100 s have a Hann taper and are moved
by 25 s. The sensors are scaled to the same power in each window. The bearings
lie 1 degree apart, the speeds go from 0.30 to 0.43 km/s, and the best speed
counts. With speeds of 0.24 to 10 km/s the strongest beams stay the same. The
largest F near 337 degrees is then 3.8, after 172 minutes and at 1.6 km/s. This
wave has no clear direction, since F is 3.7 near 7 degrees at the same time. The
other days, from 63 days before to 63 days after the event, were measured in the
same way as the day of the event. One day is missing at Windless Bight and 21 at
Warramunga, where fewer than five sensors recorded all these minutes.

**Ground motion (Section 4).** The level is the root mean square between 2 and 8
Hz over 5 s. The highest value of each second counts, divided by the median of
these values in the recording. The other nights, from 2 January 2014 to 24
October 2015, were measured in the same way. Of 658 nights 59 are left out, 50
without a recording and 9 with only a part of one. The two nights next to the
event are not counted. On 12, 16 and 21 January and 10 December 2014 a part of
the interval is missing. The night of 21 January, one of the four as strong as
the second signal, has only 53 of its 336 s, in pieces of at most 6 s, so its
high value may come from the gaps. The seismometers stand at 43.7355 S, 176.6172
W (CTZ), 43.7061 S, 172.6538 E (MQZ), 45.0440 S, 170.6446 E (ODZ), 45.8840 S,
170.5974 E (OPZ), 46.5369 S, 169.1388 E (SYZ) and 45.9540 S, 169.6310 E (TUZ).

**Earthquakes (Section 4).** The waves compared are P, S, PP, SS, PKP, PKIKP and
SKS and the two that start upwards, in the Earth model iasp91. Sound also
travels through the sea, at about 1.5 km/s. That of an earthquake of magnitude
2.8 near Puerto Rico, 12,931 km away, was due at the time of both signals, but
Panama lies across its path.

**Positions (Sections 3.1 and 5).** The infrasound stations follow from the
distances and azimuths of the bulletin, on a sphere with geocentric latitudes.
The path of the fireball is a straight line through the former position with the
velocity in the copy of 29 June 2025. The time of the source is found with the
mean and the scatter of the 36 speeds, as all times at which the sum of the five
squared deviations is within 2.71 of its minimum.

## Terms and acknowledgements

The files keep the terms of their providers. None of the providers has reviewed
or approved this work.

- **CNEOS, NASA/JPL.** Data of U.S. Government sensors, published by NASA/JPL's
  Center for Near Earth Object Studies (https://cneos.jpl.nasa.gov/fireballs/,
  retrieved on 2026-12-24), in the public domain. Older versions of the list
  are copies in the Wayback Machine of the Internet Archive.
- **GeoNet.** "We acknowledge the New Zealand GeoNet programme and its sponsors
  NHC, Earth Sciences NZ, LINZ, NEMA and MBIE for providing data/images used in
  this study." Copyright Earth Sciences New Zealand,
  [CC BY 3.0 NZ](https://creativecommons.org/licenses/by/3.0/nz/). Seismograms
  [doi:10.21420/G19Y-9D40](https://doi.org/10.21420/G19Y-9D40), earthquakes
  [doi:10.21420/0S8P-TZ38](https://doi.org/10.21420/0S8P-TZ38).
- **EarthScope.** "Data were accessed from the NSF NGF data archive operated by
  EarthScope Consortium (NSF award 2435260)." Network IM, International
  Miscellaneous Stations,
  [doi:10.7914/vefq-vh75](https://doi.org/10.7914/vefq-vh75),
  [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- **International Seismological Centre** (2026), On-line Bulletin,
  [doi:10.31905/D808B830](https://doi.org/10.31905/D808B830). One entry and its
  five readings are quoted here.
- **NOAA.** "NOAA Geostationary Operational Environmental Satellites (GOES) 16,
  17, 18 & 19 was accessed on 2026-12-24 from
  https://registry.opendata.aws/noaa-goes." NOAA's data are open and may be used
  as desired. The values in `revised_entries.csv` are measurements and not
  original NOAA data.
- **AusPass.** Australian Seismometers in Schools, network S1,
  [doi:10.7914/SN/S1](https://doi.org/10.7914/SN/S1),
  [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The recordings are
  not included.
- **U.S. Geological Survey** and **Natural Earth.** Public domain.
