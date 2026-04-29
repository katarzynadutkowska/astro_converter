# Astro Converter

A local Python astronomy converter for everyday observing calculations, implemented from standard geometry, cosmological distance relations, and physical unit definitions.

It supports:

- Browser interface served from the terminal.
- Terminal conversions with the same calculation engine.
- Angular-to-linear and linear-to-angular conversions.
- Direct distance and size unit conversions, including parsec, AU, km, light year, and Mpc.
- Frequency redshifting between rest-frame and observed-frame values.
- Frequency-to-wavelength and wavelength-to-frequency conversions.
- Approximate spectral band labels for radio, millimeter, submillimeter, infrared, optical, ultraviolet, X-ray, and gamma-ray ranges.
- Exact cosmological angular diameter distance integration.
- Trigonometric local-distance mode.
- Planck 2018 + BAO, Planck 2018, Planck 2016, WMAP9, and custom cosmology.
- Angular/cosmology units: arcdeg, arcmin, arcsec, radians, redshift, expansion factor, Mpc, kpc, pc, km, m, au, light years, light gigayears, feet, miles, and yards.

## Browser

```bash
python3 astro_converter.py web
```

By default the app serves `http://127.0.0.1:8765/` and opens the browser.
If that port is already in use, it automatically tries the next available port.

Use a different port or avoid opening the browser:

```bash
python3 astro_converter.py web --port 9000 --no-open
```

## Terminal

Convert 1 arcsec at redshift 1 to kiloparsecs:

```bash
python3 astro_converter.py convert \
  --mode angular-to-linear \
  --size 1 \
  --size-unit arcsec \
  --distance 1 \
  --distance-unit z \
  --output-unit kpc
```

Convert a physical size back to an angular size:

```bash
python3 astro_converter.py convert \
  --mode linear-to-angular \
  --size 8.23117107 \
  --size-unit kpc \
  --distance 1 \
  --distance-unit z \
  --output-unit arcsec
```

Machine-readable output:

```bash
python3 astro_converter.py convert --json --mode angular-to-linear --size 1 --size-unit arcsec --distance 1 --distance-unit z
```

Convert parsecs to AU:

```bash
python3 astro_converter.py unit --value 1 --from-unit pc --to-unit au
```

Redshift a rest-frame frequency to the observed frame:

```bash
python3 astro_converter.py redshift-frequency --value 230 --unit GHz --redshift 2 --output-unit GHz
```

Convert frequency to wavelength and report an approximate band:

```bash
python3 astro_converter.py frequency-wavelength --value 230 --input-unit GHz --output-unit mm
```

## API

When the web server is running:

```bash
curl "http://127.0.0.1:8765/api/convert?mode=angular-to-linear&size=1&size_unit=arcsec&distance=1&distance_unit=z&output_unit=kpc&method=general"
```

Additional endpoints are available at `/api/unit`, `/api/redshift-frequency`, and `/api/frequency-wavelength`.

## License and provenance

This project is released under the MIT License. See `LICENSE` for the license text and `SOURCES.md` for calculation provenance and scientific sources.

## Acknowledgements

This project was developed with assistance from OpenAI's ChatGPT for implementation, refactoring, testing, and documentation support. The design choices, scientific scope, and final review are the responsibility of the repository author.


