# Sources and Provenance

Astro Converter is an independent local Python implementation of common astronomy conversions. It does not include third-party website assets, images, stylesheets, or copied interface text.

The angular-size calculations use standard geometry and cosmological distance relations:

- Trigonometric local-distance relation: `tan(theta / 2) = l / (2D)`.
- Cosmological angular diameter distance in an FLRW universe, using radiation, matter, curvature, and cosmological-constant density terms.
- Numerical integration is performed with Simpson integration.

The frequency, wavelength, redshift, and distance-unit tools use standard physical definitions, including `nu_obs = nu_rest / (1 + z)` and `lambda = c / nu`.
