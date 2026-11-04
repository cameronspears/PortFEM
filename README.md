# portfem

Box calculators tune a bass-reflex port with a rule of thumb for the end correction: the extra length of
air that moves with the port. That rule is roughly right for a plain tube. It is guesswork for a port with
rounded (flared) ends, which most good ports have now.

`portfem` simulates the air in the box, the port and the room with finite elements. The end correction
comes out of the geometry. You get:

- **fb** for a given port and box, in about 2 seconds;
- the **port length** for a target fb;
- the port's **equivalent length** and **end correction**, to put into any box calculator.

It is checked against exact textbook results to better than 0.1 % (see [Accuracy](#accuracy)).

## Install

Needs Python 3.9 or newer.

```bash
pip install git+https://github.com/cameronspears/portfem
```

## Use

From the command line (sizes in mm, volume in litres):

```bash
portfem tune -d 35 -L 354 --flare 15 -V 2.8
```

```
fb 50.83 Hz   port 354.0 mm lip to lip
equivalent length 396.3 mm: end correction 42.3 mm = 2.418 x radius
```

Find the length for a target tuning:

```bash
portfem length -d 35 --flare 15 -V 2.8 --fb 52
```

Add `--check` to repeat the run on a finer mesh with a bigger room, and see how much the answer moves.
Add `--json` for machine-readable output. `portfem -h` lists every option.

From Python:

```python
import portfem as P

port = P.Port(diameter_mm=50, length_mm=150, flare_mm=12)
box = P.Box(volume_l=20, panel_mm=18)
print(P.tune(port, box))                     # fb_hz, equivalent_length_mm, end_correction_mm, ...
print(P.length_for(40.0, port, box))         # port length for fb = 40 Hz
```

### What you describe

| | |
|---|---|
| `diameter` | bore diameter |
| `length` | port length lip to lip, flares included |
| `flare`, `flare-out`, `flare-in` | radius of the round-over at the ends (0 = sharp edge). A round-over is a quarter circle tangent to the bore, ending on a flat face. |
| `volume` | **net** air volume: inside the box minus the port, bracing and driver |
| `panel` | thickness of the panel the port exits through; the outer lip is flush with its face |
| `baffle` | diameter of the flat face around the outer mouth (default: the box's own end) |
| `clearance` | gap from the inner mouth to the wall opposite it (default 60 mm or the bore, if bigger) |

### What fb means here

fb is the frequency where the air load on the driver (box plus port) peaks. That is the driver's
excursion minimum: the dip between the two impedance peaks you measure on a ported speaker. Measure that
dip to compare.

## Accuracy

`portfem validate` runs these checks (about 10 s on an Apple M4):

| check | result |
|---|---|
| closed tube, flanged open end, exact c / 4(L + 0.8216 a) | +0.019 % (the textbook's small-ka correction predicts +0.019 %) |
| closed tube, unflanged open end, exact c / 4(L + 0.6133 a) | −0.081 % with a 0.5 mm wall; −0.003 % extrapolated to a zero-thickness wall, which is what the formula assumes |
| mesh 2× finer | moves the answers by 0.004 % at most |
| room sphere 0.20 / 0.25 / 0.40 m | moves the answers by 0.0004 % at most |
| plain 50 mm port in a 20 L box | end correction 1.45 × radius; textbook (flanged + unflanged end) 1.43 × |

Exact references: Levine & Schwinger (1948) for the unflanged end, and the flanged-piston limit
(Norris & Sheng 1989).

### What it leaves out

- **Losses.** The model is lossless: no air friction in the port, no box leaks, no stuffing. Friction
  barely moves fb. Leaks and stuffing lower the measured fb, often by 1 to 3 %.
- **Box shape.** The box is a cylinder of your net volume, with the port on its axis. Below the box's
  first internal mode, which is far above fb in any normal box, the shape barely matters. The port's
  position in the box and its distance to nearby walls matter a little more. Set `clearance` to the real
  gap in front of the inner mouth.
- **Slot ports, several ports, or a port near a corner** are not rotationally symmetric, so they are
  out of scope.

## How it works

- Axisymmetric Helmholtz equation, quadratic (P2) triangles: [scikit-fem](https://github.com/kinnala/scikit-fem)
  for assembly, [gmsh](https://gmsh.info) for the mesh, SuperLU for the solve.
- The room is closed by an exact Dirichlet-to-Neumann map on a sphere: outgoing spherical waves for
  each Legendre mode. The sphere can sit close to the box, and it adds no false resonances.
- The mesh is graded towards every sharp edge, where the sound field is singular.
- fb is found from about 10 solves: a rational (AAA) fit of the impedance locates the peak, and solves
  are added at the predicted peak until it stops moving.
- `length_for` uses the fact that fb scales as 1 / sqrt(equivalent length), and converges in 2 to 4 runs.

## License

MIT. See [LICENSE](LICENSE).
