# 🌊 Seismic Wave Propagation

A seismic wave travelling through a layered soil model, simulated with finite differences in Python.

![Wave animation](seismic_wave.gif)

The gold star is the source. Darker gray means faster rock. Red is positive pressure and blue is negative.

## 📡 Theory, step by step

**Think of a pebble thrown into a pond.** Ripples spread in circles. In the ground it is similar: a source (a hammer, a vibrating truck, an explosive) shakes the earth and a wave spreads out.

**What happens at a boundary?** When the wave meets rock with a different velocity:

- part of it bounces back (**reflection**), like an echo from a wall;
- part of it keeps going (**transmission**) and may bend (**refraction**), like a straw that looks broken in a glass of water.

**Why does it matter?** We cannot see underground, but we can time the echoes at the surface. The time tells us how far the boundary is, and the strength tells us how much the rock changes.

## 🧮 The math, made friendly

### 1. The wave equation: the rule of the game

$$\frac{\partial^2 p}{\partial t^2} = v^2 \left(\frac{\partial^2 p}{\partial x^2} + \frac{\partial^2 p}{\partial z^2}\right) + s$$

**In plain words:** *how fast the pressure accelerates at a point depends on how different it is from its surroundings, multiplied by the velocity squared, plus whatever the source adds.*

| Term | What it tells us |
|---|---|
| $p$ | pressure: how squeezed the rock is at that point |
| $\partial^2 p / \partial t^2$ | the "acceleration" of the pressure in time |
| $\partial^2 p / \partial x^2 + \partial^2 p / \partial z^2$ | how much the point differs from its neighbors (left, right, above, below) |
| $v(x,z)$ | velocity of the rock: faster rock, faster wave |
| $s$ | the source: our "pebble" |
| $t$, $x$, $z$ | time, horizontal distance and depth |

### 2. Finite differences: teaching the computer

A computer cannot handle a continuous Earth, so we cut it into small squares of $h$ = 5 m and move in time steps of $\Delta t$ = 0.7 ms. It works like the frames of a movie:

$$p_{i,j}^{n+1} = 2p_{i,j}^{n} - p_{i,j}^{n-1} + \left(\frac{v_{i,j}\Delta t}{h}\right)^2 L_{i,j}^{n} + s_{i,j}^{n}$$

$$L_{i,j}^{n} = p_{i+1,j}^{n} + p_{i-1,j}^{n} + p_{i,j+1}^{n} + p_{i,j-1}^{n} - 4p_{i,j}^{n}$$

**In plain words:** *next frame = what we get from the current and previous frames + a push from the neighbors + the source.*

| Term | What it tells us |
|---|---|
| $i$, $j$ | which square (depth, distance) |
| $n-1$, $n$, $n+1$ | previous, current and next frame |
| $2p^{n} - p^{n-1}$ | inertia: the wave tends to keep moving |
| $L$ | the four neighbors minus four times the center |

### 3. Stability: do not skip squares

$$C = \frac{v_{max}\Delta t}{h} \le \frac{1}{\sqrt{2}} \approx 0.71$$

$C$ is the **Courant number**: the fraction of a square the fastest wave crosses in one time step. If it is too large, the numbers blow up.

**Our case:** $3500 \times 0.0007 / 5 = 0.49$. Stable ✅

We also need enough squares per wavelength, $\lambda = v / f$. The shortest one at the peak frequency is $1800/20 = 90$ m, or **18 squares**, which keeps the wave from distorting (numerical dispersion).

### 4. The Ricker source: our "tap"

$$r(t) = \left(1 - 2a\right)e^{-a}, \qquad a = \pi^2 f^2 (t - t_0)^2$$

It is a short pulse: one strong peak with a small dip on each side.

| Term | What it tells us |
|---|---|
| $r(t)$ | source strength at time $t$ |
| $f$ | peak frequency, 20 Hz. Higher means a shorter pulse and finer detail |
| $t_0$ | delay of the peak, $1.2/f$ = 0.06 s, so the source starts gently |
| $a$ | shorthand that measures how far we are from the peak |

### 5. Reflection and refraction: the echoes

$$R = \frac{v_2 - v_1}{v_2 + v_1}, \qquad T = 1 + R$$

$R$ is the reflected fraction of the pressure amplitude and $T$ the transmitted one, for a wave hitting the boundary head-on, with constant density. $v_1$ is the velocity before the boundary and $v_2$ after it.

**Example, first boundary:** $R = (2500-1800)/(2500+1800) \approx 0.16$. The echo has about 16% of the incoming amplitude. $T \approx 1.16$: the transmitted pressure is larger, but energy is still conserved, because energy also depends on the velocity.

**Snell's law** tells how much the wave bends:

$$\frac{\sin\theta_1}{v_1} = \frac{\sin\theta_2}{v_2}$$

$\theta_1$ and $\theta_2$ are measured from a line perpendicular to the boundary. Entering faster rock, the wave bends away from that line. At about 46° on the first boundary, the transmitted wave runs along the interface (**critical angle**).

### 6. The sponge: hiding the walls

The real Earth does not end where our model ends. To avoid fake echoes, we add a 40-square margin around it that gently absorbs the wave:

$$G(d) = e^{-\left[0.015\,(40 - d)\right]^2}, \quad d < 40$$

$G$ is the factor that multiplies the wave in the margin and $d$ is the distance, in squares, to the outer edge. It reduces the fake echoes but does not remove them completely.

## 🌍 Model

| Layer | Depth | Velocity |
|---|---|---|
| Top | 0 to 400 m | 1800 m/s |
| Middle | 400 m to the folded interface | 2500 m/s |
| Bottom | below $700 + 60\sin(x/200)$ m | 3500 m/s |

Grid: 1500 × 1000 m. Source depth: 100 m. Simulated time: 0.98 s.

## 📈 Seismogram

![Synthetic seismogram](seismogram.png)

Receivers every 5 m at 100 m depth record the pressure. The dashed lines are theoretical arrival times:

$$t_{direct} = t_0 + \frac{|X|}{v_1}, \qquad t_{refl} = t_0 + \frac{\sqrt{X^2 + (2H)^2}}{v_1}$$

where $X$ is the source-receiver offset, $H$ = 300 m is the depth of the first interface below the source and $v_1$ = 1800 m/s. The first reflection traces a hyperbola.

**How to read it:** each column is one receiver and time runs downwards. Farther receivers hear the wave later. At zero offset the first echo travels 600 m (down and up) and arrives at $0.06 + 600/1800 \approx 0.39$ s. The second one comes from the folded interface, at about 0.61 s at zero offset.

## ▶️ How to run

    pip install numpy matplotlib pillow
    python seismic_wave.py

It also runs in Google Colab.

## ⚠️ Limitations

Acoustic only (no shear waves), constant density, no attenuation. The top edge absorbs waves, so there is no free surface.

## 📚 References

- Alford, R. M., Kelly, K. R., & Boore, D. M. (1974). Accuracy of finite-difference modeling of the acoustic wave equation. *Geophysics*, 39(6), 834–842. https://doi.org/10.1190/1.1440470
- Cerjan, C., Kosloff, D., Kosloff, R., & Reshef, M. (1985). A nonreflecting boundary condition for discrete acoustic and elastic wave equations. *Geophysics*, 50(4), 705–708. https://doi.org/10.1190/1.1441945
- Courant, R., Friedrichs, K., & Lewy, H. (1967). On the partial difference equations of mathematical physics. *IBM Journal of Research and Development*, 11(2), 215–234. https://doi.org/10.1147/rd.112.0215
- Kelly, K. R., Ward, R. W., Treitel, S., & Alford, R. M. (1976). Synthetic seismograms: A finite-difference approach. *Geophysics*, 41(1), 2–27. https://doi.org/10.1190/1.1440605
- Ricker, N. (1953). The form and laws of propagation of seismic wavelets. *Geophysics*, 18(1), 10–40. https://doi.org/10.1190/1.1437843
- Yilmaz, Ö. (2001). *Seismic Data Analysis*. SEG. https://doi.org/10.1190/1.9781560801580
- Harris, C. R., et al. (2020). Array programming with NumPy. *Nature*, 585, 357–362. https://doi.org/10.1038/s41586-020-2649-2
- Hunter, J. D. (2007). Matplotlib: A 2D graphics environment. *Computing in Science & Engineering*, 9(3), 90–95. https://doi.org/10.1109/MCSE.2007.55

## 💡 A note

This project was made as a study exercise in seismic wave modeling. It can be improved, and suggestions are welcome!
