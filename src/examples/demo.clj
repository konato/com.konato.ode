;; Unified demo for all ODE examples with output utilities
;;
;; Run all examples and display results in multiple formats:
;; - ASCII table to console
;; - CSV export for external analysis
;; - JSON export for external tools
;;
;; Usage:
;; (load-file "src/examples/demo.clj")
;; (demo-pendulum)
;; (demo-damped-oscillator)
;; (run-all-demos)

(use 'com.konato.ode)
(use 'com.konato.output)

;;
;; Pendulum Example
;;

(defn demo-pendulum
  "Run pendulum simulation and display results with table + export"
  []
  (println "\n" (apply str (repeat 80 "=")))
  (println "PENDULUM SIMULATION - Classic Nonlinear Oscillator")
  (println (apply str (repeat 80 "=")))
  
  (let [L 1.0
        G 9.807
        PERIOD (* 2 (* Math/PI (Math/sqrt (/ L G))))
        N 200
        DT (/ (* 1.5 PERIOD) (- N 1))
        T0 0.0
        fps  {:theta #(:omega %), :omega #(* -1.0 (* (/ G L) (Math/sin (:theta %))))}
        outfps {:theta #(:theta %), :omega #(:omega %), :t #(:t %)}
        result (odesolve rk4 fps {:omega 0.0, :theta (/ (* 20 Math/PI) 180)} :t T0 (Math/round (* DT N)) DT outfps)]
    
    (println "\nSystem: dθ/dt = ω, dω/dt = -(g/L)sin(θ)")
    (println "Parameters: L = 1.0 m, g = 9.807 m/s², θ₀ = 20°, ω₀ = 0")
    (println (str "Duration: " (* 1.5 PERIOD) " s (1.5 periods), Step size: " (format "%.4f" DT) " s\n"))
    
    (format-table result)
    (output result [:csv :json] "pendulum")))

;;
;; Damped Harmonic Oscillator Example
;;

(defn demo-damped-oscillator []
  "Run damped harmonic oscillator and display results with table + export"
  (println "\n" (apply str (repeat 80 "=")))
  (println "DAMPED HARMONIC OSCILLATOR - Mass-Spring-Damper System")
  (println (apply str (repeat 80 "=")))
  
  (let [m 1.0    ; mass (kg)
        fv 2.0   ; viscous friction coefficient
        k 100.0  ; spring constant (N/m)
        fps  {:x #(:xdot %), :xdot #(/ (+ (* -1.0 k (:x %)) (* -1.0 fv (:xdot %))) m)}
        outfps {:x #(:x %), :xdot #(:xdot %), :t #(:t %)}
        result (odesolve rk4 fps {:xdot 0.0, :x 0.9} :t 0.0 2.0 0.01 outfps)]
    
    (println "\nSystem: dx/dt = ẋ, dẋ/dt = (-kx - fẋ)/m")
    (println (str "Parameters: m = " m " kg, k = " k " N/m, f = " fv " N·s/m, x₀ = 0.9 m, ẋ₀ = 0\n"))
    
    (format-table result)
    (output result [:csv :json] "damped-oscillator")))

;;
;; Integrator Example (Transfer Function: 1/s)
;;

(defn demo-integrator []
  "Run integrator (1/s transfer function) and verify accuracy"
  (println "\n" (apply str (repeat 80 "=")))
  (println "INTEGRATOR TEST - Transfer Function 1/s")
  (println (apply str (repeat 80 "=")))
  
  (let [NUM [1]
        DEN [0 1]
        inp [2]
        fps (transfer2ode NUM DEN inp)
        result (odesolve rk4 (:dotfps fps) {:x1 0.0} :t 0.0 2.0 0.01 (:outfps fps))
        final-y (last (:y1 result))]
    
    (println "\nSystem: Transfer function H(s) = 1/s with input u(t) = 2 (step)")
    (println "Expected output at t=2: 2.0 × 2 = 4.0")
    (println (str "Actual output at t=2: " (format "%.6f" final-y) "\n"))
    
    (format-table result)
    (output result [:csv :json] "integrator")))

;;
;; Error Study Example (Comparing different ODE methods)
;;

(defn demo-error-study []
  "Compare accuracy of different ODE solver methods"
  (println "\n" (apply str (repeat 80 "=")))
  (println "ERROR STUDY - Comparison of ODE Solver Methods")
  (println (apply str (repeat 80 "=")))
  
  (let [; Define test case: dy/dt = -2y, y(0) = 1, exact solution: y(t) = e^(-2t)
        N 260
        DT 0.01
        fps {:y #(* -2.0 (:y %))}
        outfps {:y #(:y %), :t #(:t %)}
        exact (fn [t] (Math/exp (* -2.0 t)))
        
        ; Solve with each method
        euler-result (odesolve euler fps {:y 1.0} :t 0.0 (- N 1) DT outfps)
        rk4-result (odesolve rk4 fps {:y 1.0} :t 0.0 (- N 1) DT outfps)
        
        ; Calculate errors
        y-exact (map exact (:t euler-result))
        euler-errors (map (fn [y-num y-ex] (Math/abs (- y-num y-ex))) (:y euler-result) y-exact)
        rk4-errors (map (fn [y-num y-ex] (Math/abs (- y-num y-ex))) (:y rk4-result) y-exact)
        
        euler-max-error (apply max euler-errors)
        rk4-max-error (apply max rk4-errors)]
    
    (println "\nSystem: dy/dt = -2y, y(0) = 1")
    (println "Exact solution: y(t) = e^(-2t)")
    (println (str "Test range: t ∈ [0, " (* (- N 1) DT) "], Steps: " N "\n"))
    
    (println (str "Euler method:     max error = " (format "%.8f" euler-max-error)))
    (println (str "RK4 method:       max error = " (format "%.8f" rk4-max-error)))
    (println (str "Improvement:      " (format "%.1f" (/ euler-max-error rk4-max-error)) "x better\n"))
    
    ; Export combined results
    (let [result {:t (:t rk4-result)
                  :y-exact y-exact
                  :y-euler (:y euler-result)
                  :y-rk4 (:y rk4-result)
                  :error-euler euler-errors
                  :error-rk4 rk4-errors}]
      (format-table result 20)
      (output result [:csv :json] "error-study"))))

;;
;; Main Demo Runner
;;

(defn run-all-demos []
  "Run all example demonstrations with full output"
  (demo-pendulum)
  (demo-damped-oscillator)
  (demo-integrator)
  (demo-error-study)
  (println "\n" (apply str (repeat 80 "=")))
  (println "All demos completed!")
  (println "Results exported to CSV and JSON files")
  (println (apply str (repeat 80 "="))))

(comment
  ;; Load and run from REPL:
  (load-file "src/examples/demo.clj")
  
  ;; Run individual demos
  (demo-pendulum)
  (demo-damped-oscillator)
  (demo-integrator)
  
  ;; Or run all at once
  (run-all-demos)
  
  ;; Check what files were created
  ;; ls -la *.csv *.json
)
