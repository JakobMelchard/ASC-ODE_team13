from math import cos, sin

from mass_spring import *


mss = MassSpringSystem3d()
mss.gravity = (0,0,-9.81)

mA = mss.add (Mass(1, (1,0,0)))
mB = mss.add (Mass(2, (2,0,0)))
f1 = mss.add (Fix( (0,0,0)) )
mss.add (Spring(1, 10, (f1, mA)))
mss.add (Spring(1, 20, (mA, mB)))


print ("state = ", mss.getState())

mss.simulate (0.1, 10)

print ("state = ", mss.getState())


mss.simulate (0.1, 10)

print ("state = ", mss.getState())

for m in mss.masses:
    print (m.mass, m.pos)

mss.masses[0].mass = 5

for m in mss.masses:
    print (m.mass, m.pos)


# Radius-one circle with consistent tangential velocity.
circle = MassSpringSystem3d()
origin = circle.add(Fix((0, 0, 0)))
bob = circle.add(Mass(2, (1, 0, 0), (0, 1, 0)))
circle.addConstraint(DistanceConstraint(1, (origin, bob)))
for _ in range(2):
    circle.simulate(0.5, 50)
x, y, z = circle.getState()
assert abs(x*x + y*y + z*z - 1) < 1e-9
assert abs(x - cos(1)) < 1e-4 and abs(y - sin(1)) < 1e-4
