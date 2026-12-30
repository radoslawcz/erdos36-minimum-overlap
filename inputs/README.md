# Witnesses and attribution

The verification ZIP contains the final witness, certificate, checkers and credits. The search ZIP also contains the files below. The same unsigned little-endian format, 876,544-cell grid, denominator and total mass apply to all five arrays.

| File | Role |
| --- | --- |
| `v1.1.0.u128le.xz` | Unchanged [v1.1.0 witness](https://github.com/radoslawcz/erdos36-minimum-overlap/blob/v1.1.0/winner.u128le.xz), included as a baseline |
| `w6_all08.u128le.xz` | Earlier array used to define the final extrapolation direction |
| `w7_876.u128le.xz` | Base for the final search |
| `w8_e35.u128le.xz` | Rounded output of the final search, before the exact two-cell transfer |
| `../winner_v2.u128le.xz` | Final result after the transfer, also included in the verification ZIP |

The search proceeded from the published v1.1.0 heights. That release used an externally supplied replay of the v1.0.0 optimizer, reported by the provider to have run on an Intel Xeon. Its score was verified in this project. The [v1.1.0 input notes](https://github.com/radoslawcz/erdos36-minimum-overlap/blob/v1.1.0/inputs/README.md) document the replay and its provenance.

## Earlier contributors

[Sonny (GoCheckYourself.org)](https://doi.org/10.5281/zenodo.25755976) refined [Milton Roberto Escobar Brunaud’s MS21](https://doi.org/10.5281/zenodo.25695088). The construction descends from [Eren Ercan](https://doi.org/10.5281/zenodo.25618379), [Filip Majchrzak](https://doi.org/10.5281/zenodo.25584372), BalAlperen, Sun, QUANTÆGIS and Corollary Labs. The adapted heights change the values while keeping the grid, scale and total mass. Preserve the upstream [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) attribution and applicable upstream terms. The [notice](../NOTICE.md) links to the original attribution and license files. See [Sonny's upper witness](https://github.com/SonnyChecksIn/erdos36-1b-bounds/tree/efd7b2ed8529c11edb9f55014fb46b3f8f2f6d04/upper).
