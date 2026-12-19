---
file_format: mystnb
kernelspec:
  name: python3
---

# Numerical diffusion

If you release a blob of moisture in a constant wind, it should move along without
changing its shape. In WAM2layers it also gets smeared out. This is called numerical
diffusion. It is not a physical process, but a side effect of solving the equations on
a grid, and it is good to know how large it is when you interpret your results.

The movie below shows an experiment with a wind of 10 m/s, grid cells of 0.25° and a
timestep of 600 seconds. We track the blob forward for one day, and then backward for
one day. The dashed circle shows where the blob would be without numerical diffusion,
and the solid ellipse shows the spread that we expect from the theory below. Both
contain 86% of the moisture.

```{code-cell} python3
:tags: [remove-input]

import matplotlib.pyplot as plt
import numpy as np
from IPython.display import HTML
from matplotlib.animation import FuncAnimation
from matplotlib.colors import LinearSegmentedColormap

from wam2layers.tracking.core import horizontal_advection

CELL = 27.8  # size of the grid cells in km (0.25 degrees)
TIMESTEP = 600  # s
N_STEPS = 144  # one day
WIND = 10  # m/s
START_VARIANCE = 3**2  # in grid cells

C = WIND * TIMESTEP / (CELL * 1000)  # fraction that moves to the next cell
winds = {
    "Wind along the grid": (C, 0),
    "Diagonal wind": (C / np.sqrt(2), C / np.sqrt(2)),
}

x = np.arange(-24, 52)
y = np.arange(44, -25, -1)  # like latitude, from north to south


def simulate(cx, cy):
    """Track a blob forward and then backward, and return all steps."""
    s = np.exp(-(x**2 + y[:, None] ** 2) / (2 * START_VARIANCE))
    u = np.full((y.size - 2, x.size - 1), cx)
    v = np.full((y.size - 1, x.size - 2), cy)
    steps = [s]
    for direction in [1] * N_STEPS + [-1] * N_STEPS:
        s = s + horizontal_advection(s, direction * u, direction * v)
        steps.append(s)
    return steps


def ellipse(centre, covariance):
    """Return the outline at a distance of two standard deviations."""
    angle = np.linspace(0, 2 * np.pi, 100)
    circle = np.array([np.cos(angle), np.sin(angle)])
    return (centre + 2 * (np.linalg.cholesky(covariance) @ circle).T).T * CELL


blues = LinearSegmentedColormap.from_list(
    "blues", [(0, "#ffffff"), (0.2, "#84b9f3"), (1, "#0e3d7e")]
)
fig, axes = plt.subplots(1, 2, figsize=(10, 4.9), layout="constrained")
results, images, perfect, expected = [], [], [], []
for ax, (title, (cx, cy)) in zip(axes, winds.items()):
    results.append(simulate(cx, cy))
    images.append(
        ax.pcolormesh(x * CELL, y * CELL, results[-1][0], cmap=blues, vmin=0, vmax=1)
    )
    perfect += ax.plot([], [], "--", color="#666666", lw=1.5)
    expected += ax.plot([], [], color="#191919", lw=1.5)
    ax.set(title=title, xlabel="Distance (km)", aspect="equal")
    ax.spines[["top", "right"]].set_visible(False)
axes[0].set_ylabel("Distance (km)")
fig.colorbar(images[0], ax=axes, label="Tracked moisture (start = 1)", shrink=0.7)
fig.legend(
    [perfect[0], expected[0]],
    ["Without numerical diffusion", "Expected from theory"],
    loc="outside lower center",
    ncols=2,
    frameon=False,
)


def draw(step):
    position = min(step, 2 * N_STEPS - step)  # forward, and then back again
    for i, (cx, cy) in enumerate(winds.values()):
        centre = position * np.array([cx, cy])
        start = START_VARIANCE * np.eye(2)
        added = step * np.array([[cx * (1 - cx), -cx * cy], [-cx * cy, cy * (1 - cy)]])
        images[i].set_array(results[i][step])
        perfect[i].set_data(*ellipse(centre, start))
        expected[i].set_data(*ellipse(centre, start + added))
    direction = "Forward" if step <= N_STEPS else "Backward"
    hours = step * TIMESTEP / 3600
    fig.suptitle(f"{direction} tracking, after {hours:.0f} hours")


draw(0)
fig.canvas.draw()
fig.set_layout_engine("none")  # keep everything in place during the movie
movie = FuncAnimation(fig, draw, frames=range(0, 2 * N_STEPS + 1, 6), interval=150)
plt.close(fig)
HTML(movie.to_jshtml(default_mode="loop"))
```

With wind along the grid, the moisture only spreads along the wind. With diagonal wind
it spreads in all directions, and slightly more across the wind than along it. Tracking
backward doesn't undo the spreading. The blob returns to where it started, but it is
smeared out twice.

## Where does it come from?

In each timestep, the wind carries the moisture over a distance that is smaller than a
grid cell. The fraction of the cell that is crossed is called the Courant number:

```{math}
C = \frac{u \Delta t}{\Delta x}
```

with $u$ the wind speed, $\Delta t$ the timestep and $\Delta x$ the size of the grid
cell. In the experiment it is about 0.2. The model doesn't know where in the cell the
moisture is. It simply moves a fraction $C$ of the moisture to the next cell, and the
rest stays behind. If you repeat this many times, some of the moisture gets ahead, and
some of it lags behind.

For a single drop of water this is a random walk: in each timestep it moves to the next
cell with probability $C$. That tells us how fast the moisture spreads. In each
timestep, the variance of its position in the direction of the wind increases by
$C (1 - C) \Delta x^2$. This is the same as diffusion with a coefficient of

```{math}
D = \frac{u \Delta x}{2} (1 - C)
```

## What does it mean for your experiment?

With a wind of 10 m/s along the grid and a timestep of 600 seconds, a drop of water ends
up about 140 km (one standard deviation) from where it should be after one day on a grid
of 0.25°, and about 210 km on a grid of 0.5°. The distance increases with the square
root of time, so after four days it is twice as large.

- A finer grid reduces numerical diffusion.
- A smaller timestep does not help. It even increases numerical diffusion a little,
  because $C$ becomes smaller. But if the timestep is too large, the model needs to
  limit the fluxes to remain stable.

This experiment only shows the effect of the numerical scheme, with a constant wind. In
a real experiment, the wind varies in space and time, and the exchange between the two
layers also spreads the moisture.
