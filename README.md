# 🌊 Seismic Wave Propagation

A seismic wave travelling through a layered soil model, simulated with finite differences in Python.

![Wave animation](seismic_wave.gif)

The gold star is the source. Darker gray means faster rock. Red is positive pressure and blue is negative.

## 📡 Theory

A source disturbs the ground and a wave spreads out. When it reaches a layer with a different velocity, part of its energy is **reflected** back and part is **transmitted**, changing direction. Seismic surveys record the reflections to image the subsurface.

## 🧮 The math

### 1. Acoustic wave equation

$$\frac{\partial^2 p}{\partial t^2} = v^2 \left(\frac{\partial^2 p}{\partial x^2} + \frac{\partial^2 p}{\partial z^2}\right) + s$$

| Symbol | Meaning |
|---|---|
| $p$ | pressure (relative units) |
| $t$ | time (s) |
| $x$, $z$ | horizontal distance and depth (m) |
| $v(x,z)$ | wave velocity (m/s) |
| $s$ | source term |

### 2. Finite differences

$$p_{i,j}^{n+1} = 2p_{i,j}^{n} - p_{i,j}^{n-1} + \left(\frac{v_{i,j}\Delta t}{h}\right)^2 L_{i,j}^{n} + s_{i,j}^{n}$$

$$L_{i,j}^{n} = p_{i+1,j}^{n} + p_{i-1,j}^{n} + p_{i,j+1}^{n} + p_{i,j-1}^{n} - 4p_{i,j}^{n}$$

| Symbol | Meaning |
|---|---|
| $i$, $j$ | grid indices in depth and distance |
| $n$ | time step |
| $\Delta t$ | time step size, 0.7 ms |
| $h$ | grid spacing, 5 m |
| $L$ | five-point Laplacian (without the division by $h^2$) |

The scheme is second order in time and space. The source amplitude is in relative units.

### 3. Stability and dispersion

For this scheme in 2D, the Courant condition is:

$$C = \frac{v_{max}\Delta t}{h} \le \frac{1}{\sqrt{2}} \approx 0.71$$

Here $v_{max}$ = 3500 m/s gives $C$ = 0.49, so the simulation is stable. The shortest wavelength at the peak frequency is 90 m, or 18 grid points, which keeps numerical dispersion low.

### 4. Ricker source

$$r(t) = \left(1 - 2a\right)e^{-a}, \qquad a = \pi^2 f^2 (t - t_0)^2$$

| Symbol | Meaning |
|---|---|
| $f$ | peak frequency, 20 Hz |
| $t_0$ | delay, $1.2/f$ = 0.06 s |

### 5. Reflection and refraction

With constant density, at normal incidence:

$$R = \frac{v_2 - v_1}{v_2 + v_1}, \qquad T = 1 + R$$

Snell's law gives the change of direction:

$$\frac{\sin\theta_1}{v_1} = \frac{\sin\theta_2}{v_2}$$

| Symbol | Meaning |
|---|---|
| $v_1$, $v_2$ | velocity above and below the interface |
| $R$, $T$ | reflected and transmitted pressure amplitude ratios |
| $\theta_1$, $\theta_2$ | angles measured from the normal to the interface |

### 6. Absorbing sponge

$$G(d) = e^{-\left[0.015\,(40 - d)\right]^2}, \quad d < 40$$

The sponge is a 40-point margin added outside the model. $G$ multiplies the wavefield there and $d$ is the distance to the outer edge, in grid points. It weakens artificial reflections but does not remove them completely.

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

where $X$ is the source-receiver offset, $H$ = 300 m is the depth of the first interface below the source and $v_1$ = 1800 m/s. The first reflection traces a hyperbola. The second one comes from the folded interface, at about 0.61 s at zero offset.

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
