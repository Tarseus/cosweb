# PGC 65661 object-level investigation

## Conclusion

The discrepant CF4 velocity is most consistently explained by a catalogue
association/confusion error, probably involving a Tully--Fisher H I measurement
from the background structure, rather than by a bad 6dFGS redshift. This is a
high-confidence inference from public records, although the unreleased CF4
object-level provenance prevents identifying the exact input spectrum.

## Evidence

- NASA/NED identifies PGC 65661 as FAIRALL 0575 at RA 313.390837 deg,
  Dec -52.731518 deg, with preferred heliocentric redshift 0.042366.
- The downloaded 6dFGS spectrum at the same position gives heliocentric
  redshift 0.042084 (quality 4); 6dFGSv gives CMB velocity 12,474 km/s.
  These independent catalogue reductions agree on the foreground redshift.
- CF4 Table 2 instead gives CMB velocity 14,394 km/s and assigns the object to
  the group dominated by PGC 66047. CF4 Table 4 gives that group's CMB velocity
  as 14,431 km/s, only 37 km/s away. The group contains 88 CF4 distance
  objects. Thus CF4 has associated PGC 65661 with the higher-redshift system.
- PGC 66047 is ESO 235-G 050 at RA 316.213989 deg, Dec -51.823361 deg with
  NED redshift 0.049077; it is not a positional alias of PGC 65661.
- NED lists two background galaxies extremely close to PGC 65661:
  PGC 85031 is 1.410 arcmin away at z=0.04850, and PGC 65655 is 2.090 arcmin
  away at z=0.04884. Their redshifts agree with the higher-redshift structure
  used by CF4, not with PGC 65661's optical spectrum.
- CF4 gives PGC 65661 both a Tully--Fisher distance and a Fundamental Plane
  distance. CF4 Tully--Fisher inputs rely on single-dish H I 21-cm line widths.
  Galaxies separated by 1.4--2.1 arcmin can fall within such observations, so
  attaching a background H I/profile or catalogue velocity to the foreground
  optical galaxy provides a coherent explanation for both the wrong velocity
  and subsequent group assignment.

## Interpretation boundary

The public evidence establishes that CF4's 14,394 km/s value is inconsistent
with the optical identity of PGC 65661 and closely tracks its assigned
background group. It does not expose the precise legacy H I observation or
database row that introduced the association. Calling the mechanism probable
beam/catalogue confusion is therefore justified; claiming a uniquely identified
instrumental spectrum is not.
