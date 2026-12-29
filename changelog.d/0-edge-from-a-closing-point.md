- **Fixed: a STEP edge from the point where a spline loop closes to a vertex
  along it could read as the whole loop.** A vertex at that point stands at
  both ends of the spline, and the wrong end ran the edge backwards. The
  edge's start now takes the spline's start there, and its end the spline's
  end.
