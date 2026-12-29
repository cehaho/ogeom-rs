- **Changed: fitting a pcurve to an edge standing past a hundredth of a
  millimetre off its spline surface no longer searches the surface at every
  sample.** Each sample takes the foot its neighbour's leads to while it
  stands within twice the offset last measured by a full search, and the
  widest offset so taken is searched for once more before it is stated. On
  random patches and edges two tenths of a millimetre off, the fits run
  about ten times faster; a file whose edges all sit off their patches reads
  faster in proportion.
