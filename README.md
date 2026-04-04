# com.konato.ode

An ordinary differential equation solvers and simulation library for Clojure.

It provides fixed-step solvers (Euler, modified Euler, RK4, parameterized Runge-Kutta variants) and a variable-step solver based on RKF45. It also includes helpers to convert state-space and transfer-function models into ODE systems.

Methods are based on:
Gerald-Wheatley, 2003, Applied Numerical Analysis, Seventh Edition, Pearson Education, ISBN 0-321-13304-8.

Copyright (c) 2009 Stephane Rousseau (stephaner gmail). All rights reserved.

- Release info: http://www.konato.com/2009/07/08/com-konato-ode

The use and distribution terms for this software are covered by the Eclipse Public License 1.0, found in epl-v10.html at the root of this distribution.

## How To Use It

Run commands from the project root.

Start a REPL with Leiningen:

```bash
lein repl
```

If lein is installed with Homebrew and not available in your PATH:

```bash
export PATH="/opt/homebrew/bin:$PATH"
```

Build a JAR:

```bash
lein jar
```

## Functions

### Top-level function for users

- `odesolve`: Solve an ODE system using either a fixed-step or variable-step solver.

### Top-level function to add ODE methods

- `make-rkp`: Make a new Runge-Kutta method using parameters.

### Data types

An ODE system is defined as a hash-map, for example:

```clojure
{:x #(:xdot %), :xdot #(/ (+ (* -1.0 k (:x %)) (* -1.0 fv (:xdot %))) m)}
{:y #(+ (* (:x %) -2.0) (* (:y %) -1.0))}
```

### Major functions

- `euler`: Evaluate an ODE system using Euler method.
- `eulerpc`: Evaluate an ODE system using improved Euler (predictor-corrector).
- `rk4`: Evaluate an ODE system using Runge-Kutta order 4.
- `rkp`: Evaluate an ODE system using parameterized Runge-Kutta.
- `rkp4`: Evaluate an ODE system using parameterized Runge-Kutta order 4.
- `rkf45`: Evaluate an ODE system using parameterized Runge-Kutta-Fehlberg order 4/5 with error estimation.
- `state2ode`: Convert state equations to an ODE system.
- `transfer2ode`: Convert a transfer function to an ODE system.

### Auxiliary functions

- `interval-seq`: Produce a sequence of numbers beginning at v0 incremented by stepsz.
- `max-vec`: Return the max value of a vector.
- `keepdecim`: Keep a fixed number of decimals.

## Examples

Tutorials are available at the StephaneR blog: http://www.konato.com/blog/

The src/examples directory contains examples to get started:

1. Damped harmonic oscillator.
2. Classic pendulum.
3. Multi-equation non-stiff system.
4. Digital PID controller.
5. Electric bicycle simulation.
6. Solver accumulated error study.

Tests used by examples in the reference book are in src/com/konato/ode/tests.

## Output Utilities (New!)

The library now includes output utilities for displaying and exporting simulation results in multiple formats.

### Available Output Functions

- `format-table`: Display results as an ASCII table in the REPL with statistics (min, max, mean)
- `to-csv`: Export results to CSV format for external analysis (Excel, R, Python, etc.)
- `to-json`: Export results to JSON format
- `output`: Combined function to use multiple export formats at once

### Usage Examples

Load the output utilities:

```clojure
(require '[com.konato.output :refer [format-table to-csv to-json output]])
```

Display results as a table with statistics:

```clojure
(load-file "src/examples/pendulum.clj")
(let [result (pendulum)]
  (format-table result))
```

Export to CSV:

```clojure
(to-csv result "my-simulation.csv")
; or with auto-generated filename (timestamp-based):
(to-csv result)
```

Export to JSON:

```clojure
(to-json result "my-simulation.json")
```

Use multiple formats at once:

```clojure
(output result [:csv :table :json] "my-sim")
; Creates: my-sim.csv, my-sim.json, and displays table in REPL
```

### Quick Start with Demo

Run all examples with full output (table + CSV/JSON export):

```clojure
(load-file "src/examples/demo.clj")
(run-all-demos)           ; Run all examples
(demo-pendulum)           ; Run just pendulum demo
(demo-damped-oscillator)  ; Run just damped oscillator
(demo-integrator)         ; Run just integrator
(demo-error-study)        ; Run just error study
```

Each demo displays formatted results and exports to:
- `pendulum.csv` / `pendulum.json`
- `damped-oscillator.csv` / `damped-oscillator.json`
- `integrator.csv` / `integrator.json`  
- `error-study.csv` / `error-study.json`

## Running samples

From the project root:

```bash
lein repl
```

Then load and run any sample.

### 1) Damped harmonic oscillator (src/examples/dampedhoscil.clj)

```clojure
(load-file "src/examples/dampedhoscil.clj")
(dampedho 1 2 100 0.9 0.0 0.0 2.0 0.01)
(transferdampedho 1 1 1 1.0 0.0 0.0 2.0 0.01)
(statedampedho 1 1 1 1.0 0.0 0.0 2.0 0.01)
```

Expected output: each call returns a map of sampled vectors (time and state/output trajectories).

### 2) Pendulum (src/examples/pendulum.clj)

```clojure
(load-file "src/examples/pendulum.clj")
(pendulum)
```

Expected output: returns a map with oscillating `:theta` and `:omega` vectors plus `:t`.

### 3) Multi-equation non-stiff system (src/examples/multisys.clj)

```clojure
(load-file "src/examples/multisys.clj")
(odesolvenonstiff)
```

Expected output: returns a map with `:y1`, `:y2`, `:y3`, and `:x` vectors.

### 4) Digital PID controller (src/examples/dpid.clj)

```clojure
(load-file "src/examples/dpid.clj")
(dpid 0.01 0 3.5 0.1 :t)
```

Expected output: returns a map containing time, torque, and continuous-state history (`:rzc`).

### 5) Electric bicycle (src/examples/ebici.clj)

```clojure
(load-file "src/examples/ebici.clj")
(ebici rk4 36 32 0 30 0.1)
```

Expected output: returns a map with `:dis`, `:vel`, `:amp`, `:pow`, and `:t` vectors.

### 6) Solver error study (src/examples/errorstudy.clj)

```clojure
(load-file "src/examples/errorstudy.clj")
(errorstudy)
```

Expected output: returns exact/reference signals and error vectors for EulerPC, RK4, and RKF45.

### 7) Integrator transfer function example (src/examples/integrator.clj)

```clojure
(load-file "src/examples/integrator.clj")
```

This file executes its sample directly when loaded and returns the computed signals.

Expected output: prints solver results and the final boolean check evaluates to `true`.

### 8) RLC circuit from state model (src/examples/rlc.clj)

```clojure
(load-file "src/examples/rlc.clj")
(rlcvcstate 1000 0.010 0.000001 [#(* 1 (step (:t %)))] 0.0 0.005 0.00001)
(rlcvcstate 200 0.010 0.000001 [#(* 1 (step (:t %)))] 0.0 0.005 0.00001)
(rlcvcstate 40 0.010 0.000001 [#(* 1 (step (:t %)))] 0.0 0.005 0.00001)
```

Expected output: each call returns a map of sampled state/output vectors showing damping behavior.

## Exporting data to gnuplot

You can use the following savedata function to export data to an external file.
It requires clojure.contrib.duck-streams.

```clojure
(use 'clojure.contrib.duck-streams)

(defn savedata
  [filename & more]
  (loop [sqs more
         onetime true]
    (if (empty? (first sqs))
      nil
      (let [toprn (map #(first %) sqs)]
        (if onetime
          (with-out-writer filename
            (doall (map #(print %) (interpose " " toprn)))
            (println))
          (with-out-append-writer filename
            (doall (map #(print %) (interpose " " toprn)))
            (println)))
        (recur (map #(rest %) sqs) false)))))
```

Usage example:

```clojure
(savedata "datafile1.dat" (:x res) (:t res))
```

## Common issues

None.

## TODO

- More tutorials
- More examples
- Additional libraries

## Tools reference

- Clojure: http://clojure.org
- test-is: http://processing.org/
