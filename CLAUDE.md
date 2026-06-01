# CLAUDE.md — Assignment 4: Flight Vehicle Guidance and Control

> Eigenstructure Assignment (EAR) for **pitch‑pointing** (longitudinal) and
> **yaw‑pointing** (lateral‑directional) manoeuvres.
> Implement **both** the *Null Space* approach (Lecture 18) and the
> *Sylvester equation* approach (Lecture 19) in MATLAB, then **compare** them.
> Submission: 5 June 2026.

---

## 0. Goal & Scope

This is an **academic assignment**. The objective is a *correct, well‑documented,
reproducible* MATLAB solution that a grader can run with one command per problem.
Favour clarity and traceability to the lecture theory over cleverness.

Two design problems, identical workflow:

| | P1 — Pitch Pointing | P2 — Yaw Pointing |
|---|---|---|
| Axis | Longitudinal | Lateral‑directional |
| States `n` | 4: `[θ, u, w, q]` | 5: `[φ, ψ, β, p, r]` |
| Inputs `m` | 3: `[δc, δLF, F_thrust]` (canard, flap, thrust) | 3: `[δw, δr, δs]` (wing‑lift panel, rudder, side‑force generator) |
| Perf. output `y` | `[θ, γ, V_EL]` | `[β, φ, ψ]` |
| Command intent | Track `θ_cmd`; hold `γ = 0`, `V = 0` | Track `ψ_cmd`; force `β = −ψ_cmd`, minimise `φ` |

**For each problem you must:**
1. Build the state space, check controllability.
2. Choose desired closed‑loop eigenvalues + desired eigenvectors that enforce the
   decoupling implied by the manoeuvre.
3. Compute the state‑feedback gain `K` **twice** — null‑space and Sylvester.
4. Add a feed‑forward command gain so the manoeuvre is *tracked* (not just regulated).
5. Simulate the manoeuvre and plot outputs + control surfaces.
6. **Compare** the two approaches (gains, eigenstructure, conditioning, robustness).

---

## 1. Theory reference (use exactly this — matches the lecture notes)

### Fundamental equation
For each desired eigenvalue `λᵢ` with closed‑loop eigenvector `vᵢ`:

```
(A − BK) vᵢ = λᵢ vᵢ      ⇒      [ λᵢI − A   B ] [ vᵢ ; wᵢ ] = 0 ,    wᵢ = K vᵢ
```

### Null Space approach (Lecture 18, 9‑step procedure)
**Phase 1 — setup**
1. Verify `(A,B)` controllable.
2. Pick `λᵢ`, `i = 1…n` (complex eigenvalues must come in conjugate pairs).
3. `S(λᵢ) = [ λᵢI − A , B ]`  (size `n × (n+m)`).
4. Null‑space basis `Nᵢ = null(S(λᵢ))` (dim `m`); partition `Nᵢ = [Nxᵢ ; Nuᵢ]` (`n` then `m` rows).

**Phase 2 — projection onto achievable subspace**
5. Define desired eigenvector `vᵈᵢ` (use `0`/`1` for states to decouple/couple,
   `NaN` = "don't care").
6. Selector matrix `Dᵢ`: rows that extract only the **numerically specified** entries of `vᵈᵢ`.
7. `pᵢ = pinv(Dᵢ Nxᵢ) (Dᵢ vᵈᵢ)`   (Moore–Penrose, handles over/under‑determined).

**Phase 3 — gain synthesis**
8. `vᵃᵢ = Nxᵢ pᵢ`,  `wᵢ = Nuᵢ pᵢ`.
9. `V = [vᵃ₁ … vᵃₙ]`, `W = [w₁ … wₙ]`, then `K = W V⁻¹`.
   **Real‑arithmetic rule:** for each complex pair replace the two complex columns of
   `V` and `W` by their real and imaginary parts before inverting, so `K` is real.

### Sylvester equation approach (Lecture 19)
```
A V − V Λ = B H ,    H = K V ,    Λ = diag(λᵢ)
vᵢ = −(λᵢI − A)⁻¹ B hᵢ            (direct, differentiable parameterisation)
K  = H V⁻¹
```
Eigenvector matching: let `Mᵢ = −(λᵢI − A)⁻¹ B` (size `n × m`). To make `vᵢ = Mᵢ hᵢ`
match the specified entries of `vᵈᵢ`:
```
hᵢ = pinv(Dᵢ Mᵢ) (Dᵢ vᵈᵢ) ,    vᵢ = Mᵢ hᵢ
H = [h₁ … hₙ] , V = [v₁ … vₙ] , K = H V⁻¹   (same real‑arithmetic rule as above)
```

> **Equivalence:** with identical `λᵢ` and identical `vᵈᵢ`, the two methods are
> mathematically equivalent (`hᵢ` plays the role of `pᵢ`), so `K_null ≈ K_syl` to
> numerical tolerance. Use that fact to **cross‑validate**. The *difference worth
> discussing* is numerical: the null‑space method avoids the singularity trap when a
> `λᵢ` sits on an open‑loop pole, while Sylvester gives a smooth `vᵢ(hᵢ)` that is
> superior for optimisation / robustness tuning via `κ(V) = ‖V‖₂‖V⁻¹‖₂`.

### Command tracking (feed‑forward, from the CGT idea, Lecture 18)
State feedback alone regulates to zero. For a manoeuvre we need the performance
output to reach a commanded value `r`. Control law:
```
u = −K x + N r
```
Steady state: `0 = (A−BK)x_ss + B N r`, `y_ss = C x_ss`. Set `y_ss = r`:
```
N = −[ C (A−BK)⁻¹ B ]⁻¹
```
This requires `C(A−BK)⁻¹B` to be square and invertible — it is here (3 outputs, 3 inputs).
*(Optional robustness upgrade: integral augmentation on the tracking error for zero
steady‑state error under model uncertainty. Mention it; feed‑forward is the baseline.)*

---

## 2. Problem data (MATLAB‑ready — copy verbatim, do not retype from memory)

```matlab
%% P1 — Longitudinal (pitch pointing).  States [theta; u; w; q]; inputs [dc; dLF; Fthrust]
A1 = [   0        0        0        1;
       -32.1    -0.0822   0.0472  -19.7;
        -0.705  -0.0558  -1.68    898;
         0      -0.317e-2 0.0303  -0.253 ];
B1 = [   0        0        0;
         0.359   -0.0479   0.218e-2;
        -0.634   -2.007   -0.744e-4;
         0.527   -0.065   -0.484e-5 ];
C1 = [   1        0        0        0;        % theta
         1        2.45e-5 -1.12e-3  0;        % gamma (flight path angle)
         0        1        0.0219   0 ];      % V_EL (velocity)

%% P2 — Lateral-directional (yaw pointing).  States [phi; psi; beta; p; r]; inputs [dw; dr; ds]
A2 = [ 0          0   0           1            0.002591;
       0          0   0           0            1;
       0.0634136  0  -0.428757    0.00281098  -0.99507;
       0          0  -12.0621     -4.87384     1.09841;
       0          0   6.37457     -0.202993   -0.390207 ];
B2 = [ 0          0           0;
       0          0           0;
       0          0.00123365  0.0069746;
       2.07524    0.0269759  -0.00636638;
       0.0397057 -0.0863931  -0.00867571 ];
% Performance output y = [beta; phi; psi] -> pick states 3,1,2
C2 = [ 0 0 1 0 0;      % beta
       1 0 0 0 0;      % phi
       0 1 0 0 0 ];    % psi
```

> ⚠️ Transcribe these once into the data file and **read them everywhere** — never
> retype matrices inside functions.

---

## 3. Decoupling specifications (design choices — tune until the sim is clean)

The eigenvalues/eigenvectors below are a **principled starting point**, not a unique
answer. Compute the open‑loop modes first (`eig(A)`), then place the desired modes to
improve damping/speed while keeping the manoeuvre physically reasonable. Iterate.

### P1 pitch pointing
- Intent: a pitch‑attitude change with **flight‑path angle and speed held constant**
  (the aircraft rotates about its own CG without climbing/accelerating).
- Desired eigenvectors: choose modes so that the dominant (fast) mode lets `θ, q`
  respond while keeping the velocity/flight‑path states (`u, w`) decoupled from the
  pitch‑pointing transient; leave the remaining mode entries as `NaN` (don't care).
- Encode `vᵈᵢ` as a `4×4` matrix with entries in `{0, 1, NaN}`; document each choice.

### P2 yaw pointing
- Intent: `ψ` command with `β = −ψ` and `φ → 0` (flat turn / nose pointing without bank).
- Selected performance states are exactly `β, φ, ψ`, matching `C2`.
- Specify desired eigenvectors so the commanded yaw mode does **not** couple into roll
  (`φ, p`), and the roll subsidence / dutch‑roll modes do not excite `ψ` or `β`
  inappropriately; `NaN` elsewhere.

> Keep a clearly commented block `Vdes` + companion eigenvalue vector `lambda` at the
> top of each `main_*` script so the grader sees the design intent immediately.

---

## 4. Required file structure

```
/src
  flight_data.m              % returns structs P1, P2 (A,B,C, state/input/output names)
  esa_nullspace.m            % [K,V,W,info]  = esa_nullspace(A,B,lambda,Vdes)
  esa_sylvester.m            % [K,V,H,info]  = esa_sylvester(A,B,lambda,Vdes)
  realify_modal.m            % converts complex conj column pairs of V,W to real/imag
  feedforward_gain.m         % N = feedforward_gain(A,B,C,K)
  simulate_pointing.m        % time response of u = -Kx + N*r to a command r
  compare_methods.m          % gains, eig error, kappa(V), robustness sweep
main_P1_pitch_pointing.m     % runs the full P1 pipeline + plots + comparison
main_P2_yaw_pointing.m       % runs the full P2 pipeline + plots + comparison
/results                     % auto-saved figures (.png) and a printed summary
```

### Function contracts (keep signatures stable)
- `esa_nullspace(A,B,lambda,Vdes)` and `esa_sylvester(A,B,lambda,Vdes)` take the **same**
  arguments and return a **real** `K`. `Vdes` is `n×n` with `NaN` = don't care.
  Internally build `Dᵢ` from the non‑`NaN` rows of column `i`.
- Both must call `realify_modal` before the final `K = W/V` (use `mldivide`/`/`, not `inv`).
- `info` should carry achieved eigenvalues, achieved eigenvectors, and `kappa = cond(V)`.

---

## 5. Per‑problem workflow (what each `main_*` script does)

1. Load data via `flight_data`.
2. Open‑loop analysis: `eig(A)`, damping/frequency (`damp`), controllability
   `rank(ctrb(A,B)) == n`. Print and comment.
3. Define `lambda` (desired closed‑loop eigenvalues) and `Vdes` (desired eigenvectors).
4. `K_ns  = esa_nullspace(A,B,lambda,Vdes);`
   `K_syl = esa_sylvester(A,B,lambda,Vdes);`
5. **Verify** each: `sort(eig(A-B*K)) ≈ sort(lambda)` within `1e-6`.
6. `N = feedforward_gain(A,B,C,K)` for each gain.
7. Build the command `r`:
   - P1: `r = [theta_cmd; 0; 0]`  (e.g. `theta_cmd = 1` deg → use rad consistently).
   - P2: `r = [-psi_cmd; 0; psi_cmd]`  (β = −ψ, φ = 0, ψ = ψ_cmd).
8. `simulate_pointing` over a sensible horizon (until steady state, e.g. 10–20 s);
   integrate with `lsim` or `ode45` on `ẋ = (A−BK)x + B N r`.
9. Plot (see §6) and run `compare_methods`.

---

## 6. Plots & evaluation (mandatory)

For **each** problem and **each** method:
- Performance outputs `y(t)` vs time — confirm the commanded channel tracks `r` and the
  others stay at their targets (P1: `γ,V ≈ 0`; P2: `β ≈ −ψ`, `φ ≈ 0`).
- Control‑surface time histories `u(t)` (check magnitudes are physically plausible / not saturating).
- State responses `x(t)`.
- A short table: open‑loop vs desired vs achieved eigenvalues.

**Comparison (`compare_methods.m`):**
- `norm(K_ns - K_syl)` — should be ~machine/solver tolerance (validates equivalence).
- `cond(V)` for each (robustness proxy).
- Robustness sweep: perturb `A` (e.g. ±10–20 % on a few aerodynamic derivatives, or
  random `ΔA`), recompute `eig(A+ΔA − B K)`, and report worst‑case eigenvalue real part
  / migration for each method. Discuss in light of the `κ(V)` bound.
- One sentence each on the **practical** difference (singularity trap vs differentiable
  parameterisation for optimisation), per Lecture 19.

---

## 7. Numerical conventions & gotchas

- **Units:** decide rad vs deg once and be consistent. Commands and plots in deg are
  fine; do the math in the units the matrices assume (treat as consistent linearised SI/rad).
- **Real gains:** always `realify_modal` before inverting; assert `max(abs(imag(K)))<1e-9`.
- **Use `K = W/V`** (right division), not `inv(V)`; check `cond(V)` and warn if huge.
- **Don't place a `λᵢ` exactly on an open‑loop pole in the Sylvester path** — `(λᵢI−A)`
  becomes singular (the "singularity trap"). If you must, nudge `λᵢ` slightly or use the
  null‑space result there, and note it.
- **Conjugate pairs:** if `λ` is complex, its conjugate must be in `lambda`, and `Vdes`
  for the conjugate column should be the conjugate spec (or let the real‑arithmetic step
  handle it from one complex column).
- **Controllability first:** if `(A,B)` is not fully controllable, arbitrary assignment
  fails — report it rather than producing a garbage `K`.
- **Don't‑care rows:** never feed `NaN` into `pinv`; the selector `Dᵢ` must drop them.
- **Validation gate:** a result is only "done" when (a) eigenvalues match, (b) `K` real,
  (c) the simulated manoeuvre shows the intended decoupling.

---

## 8. How to run / commands

```matlab
% from project root, in MATLAB
addpath('src');
main_P1_pitch_pointing      % produces P1 figures + console comparison
main_P2_yaw_pointing        % produces P2 figures + console comparison
```
No toolboxes beyond Control System Toolbox (`ctrb`, `damp`, `lsim`) are assumed;
`null`, `pinv`, `eig`, `cond` are base MATLAB. If `lsim` is unavailable, fall back to `ode45`.

---

## 9. Deliverables

- All `.m` files above, runnable as in §8.
- Figures saved to `/results`.
- A short write‑up (can be generated as a separate report) covering: model + open‑loop
  modes, chosen `λ`/`Vdes` with justification, the two `K` matrices, tracking‑sim plots,
  and the null‑space vs Sylvester comparison (equivalence + conditioning + robustness).

## 10. Working agreement for the agent

- Read `flight_data.m` before writing any analysis; never hard‑code matrices elsewhere.
- Implement and **unit‑test each function** (eigenvalue placement, real `K`, tracking)
  before wiring the `main_*` scripts.
- After each `K` is computed, immediately print the achieved eigenvalues so regressions
  are caught early.
- Keep design parameters (`lambda`, `Vdes`, command magnitude, sim horizon) at the top of
  the `main_*` scripts, clearly commented — these are the knobs the grader will inspect.