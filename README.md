# PortFEM is retired

I stopped maintaining PortFEM on December 28, 2026. If you already use it,
you don’t need to change anything. [Version 0.2.0](https://github.com/cameronspears/PortFEM/releases/tag/v0.2.0)
is the final release. The code, examples, and tests remain available.

## What PortFEM does

Find the length of a round speaker port for the box you have. Tell PortFEM your target frequency and how much space to leave behind the port. It accounts for the air and walls of the tube, including flared ends.

## Install

With Python 3.9 or newer and Git installed, run this command.

```sh
python -m pip install git+https://github.com/cameronspears/PortFEM.git@v0.2.0
```

If you already have the source, run `python -m pip install .` from the project folder.

## Fit a port in an existing box

Say the driver and braces leave 8 liters inside a box 250 mm deep. The front panel is 15 mm thick. You want a 40 mm bore tuned to 50 Hz, with at least 60 mm between the inner lip and the back wall.

```sh
portfem fit --before-port 8 --depth 250 --panel 15 --min-gap 60 -d 40 --fb 50
```

The model gives a **163.2 mm port** from lip to lip. It extends 148.2 mm into the box and leaves a 101.8 mm gap. The port takes up about 0.225 liters, leaving 7.775 liters.

Try the same command with `--depth 204`. The longest port that leaves a 60 mm gap is 159 mm, including 15 mm through the front panel. That gives about 50.50 Hz. The command explains the limit and exits with code 2. It won't give you a length that violates your gap.

Measure depth **inside** the box. Subtract the driver and braces from the volume you give `--before-port`. Don't subtract the port yourself. The [solver](portfem/ports.py) subtracts its displacement for each length it tries, following [JL Audio's volume calculation](https://support.garmin.com/en-US/?faq=EBgcdB7msJ5geOMHZH8yE6).

Check the actual width, driver, and brace positions before cutting. The model checks depth and uses a cylinder of the same volume. It can't see obstructions in your box.

## Work with a known net volume

Use `-V` when you've already subtracted the driver, braces, **and port**. These commands hold that net volume constant. The first predicts the tuning frequency of a 354 mm port. The second finds a length for 52 Hz.

```sh
portfem tune -d 35 -L 354 --flare 15 -V 2.8
portfem length -d 35 --flare 15 -V 2.8 --fb 52
```

Use millimeters for dimensions and liters for volumes. The outside lip sits flush with the front panel.

| Option | What to measure |
| --- | --- |
| `-d` | Inside diameter of the straight part |
| `-L` | Length including both flares. For a length search, this is a starting guess. |
| `--wall` | Tube wall thickness, 2 mm by default |
| `--flare` | Radius of the quarter circle at each lip. Use 0 for sharp edges. |
| `--flare-out`, `--flare-in` | Individual radii if the ends differ |
| `--panel` | Thickness of the panel the tube passes through, 3 mm by default |
| `--baffle` | Diameter of the flat face around the outer lip |
| `--clearance` | Gap behind the port for `tune` and `length`. Defaults to 60 mm or the bore diameter, whichever is greater. |

Add `--json` for the full result or `--check` to repeat the final calculation with a finer mesh and a larger room.

## Use from Python

```python
import portfem as P

port = P.Port(diameter_mm=40, length_mm=150)
cabinet = P.Cabinet(before_port_l=8, depth_mm=250, min_gap_mm=60, panel_mm=15)
print(P.length_for(50, port, cabinet))
print(P.tune(port, cabinet))  # Check the original 150 mm port in the same box.
```

## Check the results

Run `portfem validate` to compare the solver with two textbook tube resonances. To run the [tests](tests/test_portfem.py), run `python -m pip install ".[test]"` and run `python -m pytest -q`.

| Check | Result |
| --- | --- |
| Flanged open end | +0.019% from the reference frequency |
| Unflanged end with a 0.5 mm wall | −0.081%, or −0.003% extrapolated to zero thickness |
| Halve the mesh size | Less than 0.004% change in either tube |
| Change the room radius from 0.25 m to 0.2 or 0.4 m | At most 0.0004% change in either tube |

These checks measure the simulation. A finished speaker can differ because of leaks, damping material, friction, and nearby surfaces. Compare the model's tuning frequency (`fb`) with the dip between the two peaks in a measured impedance curve.

## How it works

The [model](portfem/fem.py) simulates air in the box, tube, and surrounding space. It uses [Gmsh](https://gmsh.info) to make a finer mesh near sharp edges, [scikit-fem](https://github.com/kinnala/scikit-fem) to assemble the wave equation, and SuperLU to solve it. A spherical boundary lets waves radiate outward.

The model finds the frequency where the air load on the driver peaks. It also returns the equivalent tube length for a basic box calculator. The difference between that and the physical length is the end correction.

The tube references use the low-frequency corrections of Levine and Schwinger (1948) and Norris and Sheng (1989). The model assumes one straight, centered, round port. It doesn't cover slots, bends, or multiple ports.

[MIT license](LICENSE)
