(defproject com.konato/ode "1.0.0"
  :description "Ordinary Differential Equations Solvers"
  :license {:name "Eclipse Public License"
            :url "http://www.eclipse.org/legal/epl-v10.html"}
  :dependencies [[org.clojure/clojure "1.11.1"]]
  :source-paths ["src"]
  :test-paths ["src"]
  :test-selectors {:default (fn [m] (clojure.string/includes? (str (:ns m)) "test"))})
