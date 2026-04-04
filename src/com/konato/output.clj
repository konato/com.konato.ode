;; Output utilities for ODE solver results
;;
;; Provides functions to export and display ODE simulation results in various formats:
;; - CSV/JSON file export for external analysis
;; - ASCII table display for REPL output
;; - Statistics computation (min, max, mean)
;;
;; Copyright (c) 2026 Stephane Rousseau. All rights reserved.
;; Licensed under Eclipse Public License 1.0

(ns com.konato.output
  (:require [clojure.string :as str]))

;;
;; String formatting utilities
;;

(defn keyword-to-string
  "Convert keyword to string"
  [k]
  (name k))

(defn pad-string
  "Pad string to width (right-aligned for numbers)"
  [s width]
  (let [s-str (str s)]
    (if (>= (count s-str) width)
      s-str
      (str (apply str (repeat (- width (count s-str)) " ")) s-str))))

(defn pad-left
  "Pad string to width (left-aligned)"
  [s width]
  (let [s-str (str s)]
    (if (>= (count s-str) width)
      s-str
      (str s-str (apply str (repeat (- width (count s-str)) " "))))))

(defn format-csv-value
  "Format a single value for CSV (6 decimal places for floats, always use . as separator)"
  [val]
  (if (number? val)
    (let [formatted (format "%.6f" (double val))]
      ; Replace comma with dot in case of locale-specific formatting
      (str/replace formatted "," "."))
    (str val)))

(defn format-table-value
  "Format a value for table display (with locale-independent decimal)"
  [val]
  (if (number? val)
    (let [formatted (format "%.6f" (double val))]
      (str/replace formatted "," "."))
    (str val)))

;;
;; Utility functions
;;

(defn get-timestamp
  "Return current timestamp as string: YYYY-MM-DD-HH-MM-SS"
  []
  (let [now (java.time.LocalDateTime/now)
        fmt (java.time.format.DateTimeFormatter/ofPattern "yyyy-MM-dd-HH-mm-ss")]
    (.format now fmt)))

(defn get-all-vars
  "Extract all variable names from result map, sorted (time variable last if present)"
  [result-map]
  (let [keys (keys result-map)
        time-keys (filter #(= % :t) keys)
        other-keys (sort (filter #(not= % :t) keys))]
    (concat other-keys time-keys)))

(defn get-vector-length
  "Get the length of vectors in the result map"
  [result-map]
  (count (first (vals result-map))))

(defn transpose-results
  "Convert {:x [1 2 3], :y [4 5 6]} to ([1 4] [2 5] [3 6])"
  [result-map vars]
  (let [len (get-vector-length result-map)
        vectors (map #(get result-map %) vars)]
    (apply map vector vectors)))

(defn compute-stats
  "Compute min, max, mean for a vector"
  [v]
  (if (empty? v)
    {:min nil :max nil :mean nil}
    (let [n (count v)
          first-val (first v)
          {:keys [min max sum]}
          (reduce (fn [{:keys [min max sum]} x]
                    {:min (if (< x min) x min)
                     :max (if (> x max) x max)
                     :sum (+ sum x)})
                  {:min first-val :max first-val :sum first-val}
                  (rest v))]
      {:min min
       :max max
       :mean (/ sum n)})))

;;
;; CSV Export
;;

(defn to-csv-string
  "Convert result map to CSV format string"
  [result-map]
  (let [vars (get-all-vars result-map)
        header (str/join "," (map name vars))
        rows (transpose-results result-map vars)
        csv-rows (map #(str/join "," (map format-csv-value %)) rows)
        csv-content (str/join "\n" (cons header csv-rows))]
    csv-content))

(defn to-csv
  "Export ODE results to CSV file
   Usage: (to-csv result \"output.csv\")
   If filename not provided, generates: function-name-YYYY-MM-DD-HH-MM-SS.csv"
  ([result-map]
   (to-csv result-map (str "ode-result-" (get-timestamp) ".csv")))
  ([result-map filename]
   (spit filename (to-csv-string result-map))
   (println (str "✓ CSV exported to: " filename))
   result-map))

;;
;; JSON Export
;;

(defn- format-json-string
  "Escape a string for safe JSON output."
  [s]
  (pr-str (str s)))

(defn- format-json-value
  "Format a value for JSON output."
  [v]
  (cond
    (nil? v) "null"
    (string? v) (format-json-string v)
    (keyword? v) (format-json-string (name v))
    (or (number? v) (true? v) (false? v)) (str v)
    :else (format-json-string v)))

(defn to-json-string
  "Convert result map to JSON format string"
  [result-map]
  (let [vars (get-all-vars result-map)
        rows (transpose-results result-map vars)
        entries (str/join ", "
                  (map
                    (fn [row]
                      (str "{"
                           (str/join ", "
                                     (map (fn [k v]
                                            (str (format-json-string (name k))
                                                 ": "
                                                 (format-json-value v)))
                                          vars row))
                           "}"))
                    rows))]
    (str "[" entries "]")))

(defn to-json
  "Export ODE results to JSON file
   Usage: (to-json result \"output.json\")"
  ([result-map]
   (to-json result-map (str "ode-result-" (get-timestamp) ".json")))
  ([result-map filename]
   (spit filename (to-json-string result-map))
   (println (str "✓ JSON exported to: " filename))
   result-map))

;;
;; Console Table Display
;;

(defn format-table
  "Display ODE results as ASCII table in REPL
   Shows first 5, middle 3, and last 5 rows (if more than 20 rows)"
  ([result-map]
   (format-table result-map nil))
  ([result-map limit]
   (let [vars (get-all-vars result-map)
         rows (transpose-results result-map vars)
         n (count rows)
         ellipsis-row (vec (cons "..." (repeat (max 0 (dec (count vars))) "")))
         
         ; Determine which rows to display
         displayed-rows (cond
                          (<= n 20) rows
                          (nil? limit) (concat (take 5 rows) 
                                               (list ellipsis-row)
                                               (take 3 (drop (- n 4) rows))
                                               (take-last 5 rows))
                          :else (take limit rows))
         
         ; Calculate column widths
         col-widths (map (fn [var]
                          (max (count (name var))
                               (apply max (map (fn [row]
                                                (let [idx (.indexOf vars var)
                                                      val (nth row idx)]
                                                  (count (format-table-value val))))
                                              rows))))
                         vars)
         
         ; Build header
         header-cells (map-indexed (fn [i var]
                                    (pad-left (name var) (nth col-widths i)))
                                  vars)
         header-line (str/join " | " header-cells)
         separator (str/join "-+-" (map #(apply str (repeat % "-")) col-widths))
         
         ; Build data rows
         data-lines (map (fn [row]
                          (str/join " | " 
                            (map-indexed (fn [i val]
                                          (pad-string (format-table-value val) (nth col-widths i)))
                                        row)))
                        displayed-rows)
         
         ; Build stats footer
         stats-lines (map (fn [var]
                           (let [idx (.indexOf vars var)
                                 values (map #(nth % idx) rows)
                                 stats (compute-stats values)
                                 col-width (nth col-widths idx)
                                 fmt-min (format-table-value (:min stats))
                                 fmt-max (format-table-value (:max stats))
                                 fmt-mean (format-table-value (:mean stats))]
                             (str (pad-left (name var) col-width)
                                  " | min: " fmt-min
                                  " | max: " fmt-max
                                  " | mean: " fmt-mean)))
                         vars)
         
         ; Combine all parts
         table (str/join "\n"
                  (concat
                    [header-line separator]
                    data-lines
                    [separator]
                    stats-lines))]
     
     (println table)
     (println (str "\nTotal points: " n))
     result-map)))

;;
;; Combined output with format selection
;;

(defn output
  "Output results with specified format(s)
   
   Usage examples:
   (output result :csv)              ; Export to CSV only
   (output result :table)            ; Display table in REPL
   (output result :json)             ; Export to JSON only
   (output result [:csv :table])     ; Both CSV and table
   (output result [:csv :table :json] \"myprefix\") ; All formats with custom filename prefix
   "
  ([result-map formats] 
   (output result-map formats nil))
  ([result-map formats filename-prefix]
   (let [format-list (if (coll? formats) formats [formats])
         prefix (or filename-prefix (str "ode-result-" (get-timestamp)))]
     
     (doseq [fmt format-list]
       (case fmt
         :csv (to-csv result-map (str prefix ".csv"))
         :json (to-json result-map (str prefix ".json"))
         :table (format-table result-map)
         (println (str "Unknown format: " fmt))))
     
     result-map)))

;;
;; Convenience function for examples
;;

(defn demo
  "Convenient wrapper for running examples with output
   Displays table and exports both CSV and JSON
   
   Usage: (demo (pendulum))
   "
  [result-map]
  (format-table result-map)
  (output result-map [:csv :json])
  result-map)
