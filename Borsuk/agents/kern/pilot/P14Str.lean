set_option Elab.async false
set_option profiler true
set_option profiler.threshold 1
#eval "MARK eq"
theorem t1 : (("C" : String) = "C") := by decide +kernel
#eval "MARK ne"
theorem t2 : (("C" : String) ≠ "P") := by decide +kernel
#eval "MARK toNat"
theorem t3 : ("12345".toNat?.getD 0) = 12345 := by decide +kernel
#eval "MARK toInt"
theorem t4 : ("-678".toInt?.getD 0) = -678 := by decide +kernel
#eval "MARK end"
