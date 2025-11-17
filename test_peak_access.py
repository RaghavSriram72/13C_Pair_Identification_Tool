#!/usr/bin/env python3
"""Quick test to verify peak access works."""

import sys
import numpy as np
import pymzml

input_file = sys.argv[1] if len(sys.argv) > 1 else "250912_staff_CAD_C8-1.mzML"

print(f"Testing peak access in: {input_file}\n")

run = pymzml.run.Reader(input_file)
scan_count = 0
peaks_found = 0

for spectrum in run:
    scan_count += 1
    
    # Use the new method
    peaks = None
    if hasattr(spectrum, 'mz') and hasattr(spectrum, 'i'):
        mz_array = spectrum.mz
        i_array = spectrum.i
        if mz_array is not None and i_array is not None:
            if len(mz_array) > 0 and len(mz_array) == len(i_array):
                peaks = np.column_stack((mz_array, i_array))
                peaks_found += 1
                if scan_count <= 3:
                    print(f"Scan {scan_count}: Found {len(peaks)} peaks")
                    print(f"  First peak: m/z={peaks[0, 0]:.6f}, intensity={peaks[0, 1]:.2f}")
                    print(f"  Last peak: m/z={peaks[-1, 0]:.6f}, intensity={peaks[-1, 1]:.2f}")
                    print()
    
    if scan_count >= 10:
        break

print(f"Total scans checked: {scan_count}")
print(f"Scans with peaks: {peaks_found}")
print("\n✓ Peak access is working!" if peaks_found > 0 else "\n✗ No peaks found")

