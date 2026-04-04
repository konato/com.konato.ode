(require '[com.konato.output :refer [format-table to-csv to-json]])
(require '[com.konato.ode :refer [odesolve rk4]])

; Simple pendulum test
(let [L 1.0
      G 9.807
      PERIOD (* 2 (* Math/PI (Math/sqrt (/ L G))))
      N 20
      DT (/ (* 1.5 PERIOD) (- N 1))
      T0 0.0
      fps  {:theta #(:omega %), :omega #(* -1.0 (* (/ G L) (Math/sin (:theta %))))}
      outfps {:theta #(:theta %), :omega #(:omega %), :t #(:t %)}
      result (odesolve rk4 fps {:omega 0.0, :theta (/ (* 20 Math/PI) 180)} :t T0 (Math/round (* DT N)) DT outfps)]
  
  (println "=== PENDULUM DEMO ===\n")
  (format-table result)
  
  (println "\n=== Exporting to CSV ===")
  (to-csv result "demo-pendulum.csv")
  
  (println "\n=== Exporting to JSON ===")
  (to-json result "demo-pendulum.json")
  
  (println "\n✓ Demo completed successfully!"))
