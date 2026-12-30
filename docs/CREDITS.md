# Sources and terms

## CT data and meshes

Vesuvius Challenge – CT Scans of Herculaneum Papyri. Credited contributors include Giorgio Angelotti, Stephen Parsons, Sean Johnson, Elian Rafael Dal Prà, Johannes Rudolph, Paul Tafforeau, Alessandro Mirone, Paul Henderson, Hendrik Schilling, Forrest McDonald, David Josey, Youssef Nader, C. Seth Parker and W. Brent Seales. Papyri are held by the Biblioteca Nazionale di Napoli ‘Vittorio Emanuele III’, Officina dei Papiri Ercolanesi.

See the [official data page](https://scrollprize.org/data), [data browser](https://scrollprize.org/data_browser) and [competition rules](https://scrollprize.org/prizes). Observe the [CC BY-NC 4.0 license](https://creativecommons.org/licenses/by-nc/4.0/) and the terms attached to each source. This project samples, aligns and compares CT blocks, measures local shifts, estimates coordinate transforms and displays standardized sections and differences. The source data and derived data are distinct from the MIT code. Treat the tables, location and model parameters, derived measurements and CT examples as CC BY-NC 4.0 to the extent covered by the original data license.

No input volumes, mesh files, trained neural network weights or ink results are packaged. [The demo manifest](../examples/meshes.json) links the three published meshes used to check conversion. The surfaces are the work of their original contributors. The converter creates a separate geometry candidate only when requested.

## Community comparison

Thanks to [campbelltron1](https://github.com/ScrollPrize/villa/issues/3139) for the published pairing and affine transforms for the December reconstructions. Comparison numbers and provenance URLs are recorded with every scroll in `docs/pairs`. The numerical baseline is the inverse of the published December-to-original matrix. It also centers the validation crop in Z. It does not enter the fit. We do not claim to have discovered the volume pairings or to be the first to register these scans.

The optional measurement replay uses the [VC-Delta3D codec](https://pypi.org/project/vc-delta3d/) and separate libraries under their own terms. Papyrus Pair is independent software. No affiliation with the organizing team or endorsement by a data provider is implied.
