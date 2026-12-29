- **Added: `brep::read` reads a spline surface flagged periodic.** The record
  is unrolled over the period it states, each way it is flagged, and clamped
  there exactly, as a periodic spline curve is; it was refused whole. A face
  whose chart curves stay within the period reads and writes back the same. A
  face crossing the surface's seam is refused by name, with the parameter
  and the period it leaves, and a sweep of a periodic curve is still refused.
