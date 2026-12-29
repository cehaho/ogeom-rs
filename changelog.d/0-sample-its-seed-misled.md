- **Fixed: an edge on its spline surface could be refused as standing off it
  where the caller's cap is small.** A pcurve fit follows the curve's foot
  from sample to sample, and on a creased patch the foot can keep to the side
  the curve has left. The widest offset past the cap is now searched for over
  the whole surface before the edge is refused.
