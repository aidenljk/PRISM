"""Check the short-cylinder quadrature independently of the renderer (standard library only)."""
import math
import random

def check():
    rng = random.Random(267)
    for slices in [1, 2, 3, 4, 5, 7, 11, 32, 101, 1031]:
        queries = min(4, slices)
        # Each interval between consecutive multiples of 1/slices has constant selected indices.
        hits = [0] * slices
        for i in range(slices):
            u = (i + .5) / slices
            selected = [int((j+u)*slices/queries) for j in range(queries)]
            assert len(set(selected)) == queries
            for h in selected:
                hits[h] += 1
        assert set(hits) == {queries}
        steps = [rng.random() for _ in range(slices)]
        assert math.isclose(sum(n*x/queries for n,x in zip(hits,steps)), sum(steps), rel_tol=1e-12)
    # Oriented cylinder with half-height <= R/2 and disk radius sqrt(3)R/2.
    # Verify the eight-cell bound for random orientations, offsets and negative coordinates.
    for _ in range(50000):
        radius = 10 ** rng.uniform(-3, 1)
        scale = .5/radius
        p = [rng.uniform(-50, 50) for _ in range(3)]
        phi, z = rng.uniform(0, 2*math.pi), rng.uniform(-1,1)
        a, b, h = math.cos(phi), math.sin(phi), math.sqrt(1-z*z)
        d = (h*a,h*b,z)
        theta = rng.uniform(0,2*math.pi)
        t = rng.uniform(-.5,.5)*radius
        r = math.sqrt(.75*rng.random())*radius
        x,y = r*math.cos(theta),r*math.sin(theta)
        offset = [t*d[i]+x*u+y*v for i,(u,v) in enumerate(zip((-b,a,0),(-a*z,-b*z,h)))]
        assert sum(q*q for q in offset) <= radius**2*(1+1e-12)
        for base,q in zip(p,offset):
            assert math.floor((base+q)*scale)-math.floor(base*scale-.5) in (0,1)
    print("PASS: 10 slice counts, 50000 oriented cylinder queries")
if __name__ == '__main__':
    check()