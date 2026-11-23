# Former meshes

One STL per channel (mm), loaded in file-name order. All meshes are on the same cylinder (radius 175.8 mm, z = -130 to 170 mm).

- `L<k>_sym_10mm.stl`: full layer k, half cylinder (azimuth -90 to 90 deg) mirrored by the symmetric design, 10 mm mesh.
- `S<kk>_<size>.stl`: sector kk (z > 0: top, z < 0: bottom), mesh size 10 mm ('1-1-8') or 6 mm ('1-1-16').

| Coil | Sector | Position | Azimuth centre (deg) |
|---|---|---|---|
| '1-1-8' | `S01_10mm` | top | -45 |
| '1-1-8' | `S02_10mm` | top | 45 |
| '1-1-8' | `S03_10mm` | top | 135 |
| '1-1-8' | `S04_10mm` | top | -135 |
| '1-1-8' | `S05_10mm` | bottom | -45 |
| '1-1-8' | `S06_10mm` | bottom | 45 |
| '1-1-8' | `S07_10mm` | bottom | 135 |
| '1-1-8' | `S08_10mm` | bottom | -135 |
| '1-1-16' | `S01_6mm` | bottom | -22.5 |
| '1-1-16' | `S02_6mm` | top | -67.5 |
| '1-1-16' | `S03_6mm` | top | -22.5 |
| '1-1-16' | `S04_6mm` | bottom | 112.5 |
| '1-1-16' | `S05_6mm` | bottom | 157.5 |
| '1-1-16' | `S06_6mm` | top | 112.5 |
| '1-1-16' | `S07_6mm` | top | 157.5 |
| '1-1-16' | `S08_6mm` | bottom | 67.5 |
| '1-1-16' | `S09_6mm` | bottom | 22.5 |
| '1-1-16' | `S10_6mm` | top | 67.5 |
| '1-1-16' | `S11_6mm` | top | 22.5 |
| '1-1-16' | `S12_6mm` | bottom | -112.5 |
| '1-1-16' | `S13_6mm` | bottom | -157.5 |
| '1-1-16' | `S14_6mm` | top | -112.5 |
| '1-1-16' | `S15_6mm` | top | -157.5 |
| '1-1-16' | `S16_6mm` | bottom | -67.5 |
