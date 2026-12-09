# pf-output.ctl — controls pf_output.txt writer
#
# This file is optional. If absent, defaults apply (hrus=all, freq=30).
# Parsing is tolerant of whitespace, case in keys, and trailing '#' comments.
#
# Keys:
#   hrus = all                  → every permafrost HRU (default)
#        = 100                  → only HRU 100
#        = 100, 217, 303        → only those three HRUs
#
#   freq = N                    → write every N days (1 = daily; default 30)
#
# Up to 64 HRU IDs in the list.

# CALIBRATION MODE (fast): one HRU, once a year.  pf_output.txt is not read by
# the calibration tool.  For the final diagnostic run use:  hrus = all / freq = 1
#hrus = 1
#freq = 365

# ── Alternative configurations ──────────────────────────────────────────
# Uncomment one of the following blocks to switch modes.
#
# Daily output for a single HRU (debugging one site):
   hrus = all
   freq = 1
#
# Weekly output for a handful of diagnostic HRUs:
#   hrus = 100, 217, 303
#   freq = 7
#
# Monthly output for every permafrost HRU (coarse basin-wide monitoring):
#   hrus = all
#   freq = 30
