- **Fixed: a STEP edge shorter than its vertex's tolerance, its two ends one
  vertex, read as its whole curve.** Where the curve does not close, the edge
  takes the stretch its pcurves cover; it read as the curve from end to end,
  often a millimetre or more past its faces, and the vertex was widened to
  match. An edge whose curve leaves its surface aslant now states the full
  distance it stands from it, where the part square to the curve fell short
  and a later rebuild of the face could refuse the edge.
