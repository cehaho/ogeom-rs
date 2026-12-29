- **Fixed: a segment crossing a spline surface that closes a whole turn in one
  span could take tens of seconds.** Seeding their meeting halves the
  surface's Bézier patches the way each runs farther, which was read between
  a patch's ends: a closed patch read as running nowhere round its turn, was
  only halved across it, and gave millions of seeds. The way is read along
  the control net.
