# Witnesses and attribution

Both ZIPs contain the final witness, certificate, checkers and credits. The search ZIP also provides the input files listed below. All five arrays use the same unsigned little-endian format, 876,544-cell grid, denominator and total mass.

| File | Role |
| --- | --- |
| `v1.1.0.u128le.xz` | [v1.1.0](https://github.com/radoslawcz/erdos36-minimum-overlap/blob/v1.1.0/winner.u128le.xz), also called p7, used for earlier extrapolations |
| `v1.2.0.u128le.xz` | [v1.2.0](https://doi.org/10.5281/zenodo.25788852), the starting witness for the series and the baseline for `verify.py --against` |
| `v8_fresh.u128le.xz` | Input to the final numerical run |
| `v9_fresh.u128le.xz` | Rounded output of that run before the exact transfer |
| `../winner_v4.u128le.xz` | Final v1.3.0 witness after the transfer |

The v1.2.0 search continued from v1.1.0, which used an externally supplied replay of the v1.0.0 optimizer. The provider reported running it on an Intel Xeon. Its score was verified in this project. The [v1.1.0 input notes](https://github.com/radoslawcz/erdos36-minimum-overlap/blob/v1.1.0/inputs/README.md) document that replay.

## Earlier contributors

[Sonny (GoCheckYourself.org)](https://doi.org/10.5281/zenodo.25755976) refined [Milton Roberto Escobar Brunaud’s MS21](https://doi.org/10.5281/zenodo.25695088). The construction descends from [Eren Ercan](https://doi.org/10.5281/zenodo.25618379), [Filip Majchrzak](https://doi.org/10.5281/zenodo.25584372), BalAlperen, Sun, QUANTÆGIS and Corollary Labs. The adapted heights change the values while keeping the grid, scale and total mass. Preserve the upstream [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) attribution and applicable upstream terms. The [notice](../NOTICE.md) links to the original attribution and license files. See [Sonny's upper witness](https://github.com/SonnyChecksIn/erdos36-1b-bounds/tree/efd7b2ed8529c11edb9f55014fb46b3f8f2f6d04/upper).
