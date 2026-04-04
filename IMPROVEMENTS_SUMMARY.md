# ODE Solver - Output Format Improvements

## New Capabilities

### 1. **Better Console Display** - ASCII Tables with Statistics

Display simulation results as formatted tables directly in the REPL:

```clojure
(require '[com.konato.output :refer [format-table]])
(format-table (pendulum))
```

Output shows:
- Aligned columns for all variables
- First 5 + last 5 rows (smart pagination for large datasets)
- Statistics footer: min, max, mean per variable
- Total point count

### 2. **File Export** - Multiple Formats

#### CSV Export
```clojure
(to-csv result "simulation.csv")
; Auto-filename: (to-csv result)
```

- Standard CSV format with headers
- 6 decimal places precision
- Compatible with Excel, R, Python, etc.

#### JSON Export  
```clojure
(to-json result "simulation.json")
; Auto-filename: (to-json result)
```

- Structured JSON array format
- Each row as a dictionary with variable names
- Compatible with any JSON parser

### 3. **Combined Output** - Multiple Formats at Once

```clojure
; Export to both CSV and JSON
(output result [:csv :json] "my-sim")

; Display table + export both formats
(output result [:csv :table :json])
```

### 4. **Example Wrappers** - Pre-built Demos

Run complete examples with automatic output:

```clojure
(load-file "src/examples/demo.clj")

(demo-pendulum)           ; Runs pendulum with table + export
(demo-damped-oscillator)  ; Runs damped oscillator with table + export
(demo-integrator)         ; Runs integrator test with table + export
(demo-error-study)        ; Compares ODE methods with table + export

(run-all-demos)           ; Execute all examples sequentially
```

Each demo:
- Displays formatted table in REPL
- Exports to `name.csv` and `name.json`
- Includes system parameters and initial conditions
- Shows key metrics (periods, errors, etc.)

## File Locations

### Core Implementation
- `/src/com/konato/output.clj` - Output utilities module (~250 lines)
- `/src/examples/demo.clj` - Demo runner with 4 examples (~200 lines)

### Documentation
- `README.md` - Added "Output Utilities" section with examples

## Features

✅ Locale-independent decimal formatting (uses . not ,)
✅ Automatic variable detection and sorting
✅ Statistics computation per variable (min, max, mean)
✅ Smart row pagination for large datasets
✅ Backward compatible - original functions unchanged
✅ No external dependencies - uses Clojure stdlib only

## Quick Start

```bash
cd /path/to/com.konato.ode

# Start REPL
lein repl

# Run demo with full output
(load-file "src/examples/demo.clj")
(demo-pendulum)

# Access files in current directory
; ls -la *.csv *.json
```

## Example Output

### Console Table
```
omega     | theta     | t       
----------+-----------+---------
 0.000000 |  0.349066 | 0.000000
-0.510709 |  0.307802 | 0.158398
-0.903418 |  0.193553 | 0.316796
...
----------+-----------+---------
omega     | min: -1.085745 | max: 1.062763 | mean: -0.217557
theta     | min: -0.347433 | max: 0.349066 | mean: 0.002680
t        | min: 0.000000 | max: 3.009560 | mean: 1.504780

Total points: 20
```

### CSV Format
```csv
omega,theta,t
0.000000,0.349066,0.000000
-0.510709,0.307802,0.158398
-0.903418,0.193553,0.316796
```

### JSON Format
```json
[
  {"omega": 0.000000, "theta": 0.349066, "t": 0.000000},
  {"omega": -0.510709, "theta": 0.307802, "t": 0.158398},
  ...
]
```

## Phase 2 (Future - Optional)

- Gnuplot integration for automatic plot generation
- Data statistics module (FFT, period detection, etc.)
- Interactive web dashboard for result exploration
