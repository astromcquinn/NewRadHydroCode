# When the sources disappear: `rt_without_sources`

*2026-12-27. An external audit reported that the radiation freezes when no
source is left. Confirmed; it is the original's behaviour and stays the
default.*

## 1. What the original does

After the first `zdata1` output the full loop calls the RT of a hydro step
only if that step's catalogue has a source (`Nsource > 0`). In a step without
one, nothing that lives inside the RT happens:

- the photons in flight stay where they are, and stop ionizing and heating;
- no recombination, no collisional ionization, no atomic or Compton cooling
  (the gas still cools adiabatically in the hydro);
- the X-ray background (`xray_heating`) does not act, since it is applied in
  the RT substeps. This includes the steps *before the first source*;
- `Luv` and `sfr` in `stats.txt` keep the last source's values.

Everything resumes from that state when a source returns.

**Does it matter?** In the runs of this repository `Nsource` never returned to
0 after the first source, so no stored result changes. It matters for a
source that switches off, for a small box whose few halos fall below the
source threshold, and for X-ray preheating before the first source.

## 2. `rt_without_sources = 1`

The RT runs in every hydro step after the first `zdata1` output, with an empty
source list when there is none (the luminosities are cleared, so vanished
sources do not shine). Default 0: the original, byte for byte. A C++ flag
only; it is a parameter and not a state, so restarts need nothing new. The
cost is that of the chemistry in the steps without a source. The
plane-parallel mode has its own condition and ignores the flag.

**Decision (user, 2026-12-29):** production keeps `rt_without_sources = 0`.

## 3. The benchmark (`tests/source_off_check.py`)

Uniform gas, 16³, 4 Mpc/h, one source from z ≈ 30 to 20 and none after, run to
z = 9.2, with the fixed physics. Once the photons are gone a cell obeys

    dx_HII/dt  = n_e [Γ_c(T) x_HI − α_B(T) x_HII]            (He alike)
    du/dt      = −2 H u − Λ(n_e, x, T) − Λ_Compton,   u = 3/2 k T n_tot/n_H

which the test integrates on its own (RK4 in a, rates written out again from
the fits listed in `src/rt_rates.cpp`, so it checks the time integration and
which steps the chemistry runs in, not the fits). The cell at the source, from
z = 18.13, `rt_method = rays`:

| z | x_HII, run | independent | T [K], run | independent |
|---|---|---|---|---|
| 16.22 | 0.2061 | 0.2032 | 472.5 | 466.1 |
| 12.95 | 0.0815 | 0.0802 | 200.7 | 198.6 |
| 9.17 | 0.0405 | 0.0400 | 92.2 | 91.5 |

Largest difference in any step: 1.6 % in x_HII and 1.4 % in T for the rays, 1.7 %
and 1.4 % for M1 and OTVET (the test allows 5 %). With the default the
box keeps x_HII,V = 0.0228 to the end; with the flag it falls to 0.0020.
The test also checks that the two settings are byte-identical while the source
is on, that the photons in flight decay, and that restarts from the last step
with the source and from the first two without are byte-identical.
ctests: `source_off_{rays,m1,otvet}`, `amrex_source_off_{rays,m1,otvet}`.
