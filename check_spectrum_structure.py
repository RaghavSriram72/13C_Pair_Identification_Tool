#!/usr/bin/env python3
"""Check the structure of spectrum objects in pymzml."""

import sys
import pymzml

input_file = sys.argv[1] if len(sys.argv) > 1 else "250912_staff_CAD_C8-1.mzML"

print(f"Reading: {input_file}\n")
run = pymzml.run.Reader(input_file)

scan_count = 0
for spectrum in run:
    scan_count += 1
    
    print(f"=== Scan {scan_count} ===")
    print(f"Type: {type(spectrum)}")
    print(f"ID: {getattr(spectrum, 'ID', 'N/A')}")
    
    # Check what attributes/methods are available
    print("\nAvailable attributes/methods:")
    attrs = [attr for attr in dir(spectrum) if not attr.startswith('_')]
    for attr in attrs[:20]:  # Show first 20
        try:
            obj = getattr(spectrum, attr)
            obj_type = type(obj).__name__
            if callable(obj):
                print(f"  {attr}() - method")
            else:
                print(f"  {attr} - {obj_type}")
        except:
            pass
    
    # Try different ways to get peaks
    print("\nTrying to get peaks:")
    
    # Method 1: spectrum.peaks()
    try:
        if callable(spectrum.peaks):
            peaks1 = spectrum.peaks()
            print(f"  spectrum.peaks() -> {type(peaks1)}, length: {len(peaks1) if hasattr(peaks1, '__len__') else 'N/A'}")
            if peaks1 and len(peaks1) > 0:
                print(f"    First peak: {peaks1[0]}")
        else:
            peaks1 = spectrum.peaks
            print(f"  spectrum.peaks -> {type(peaks1)}, length: {len(peaks1) if hasattr(peaks1, '__len__') else 'N/A'}")
    except Exception as e:
        print(f"  spectrum.peaks failed: {e}")
    
    # Method 2: spectrum.mz / spectrum.i
    try:
        if hasattr(spectrum, 'mz'):
            mz = spectrum.mz
            print(f"  spectrum.mz -> {type(mz)}, length: {len(mz) if hasattr(mz, '__len__') else 'N/A'}")
            if hasattr(spectrum, 'i'):
                i = spectrum.i
                print(f"  spectrum.i -> {type(i)}, length: {len(i) if hasattr(i, '__len__') else 'N/A'}")
    except Exception as e:
        print(f"  spectrum.mz/i failed: {e}")
    
    # Method 3: spectrum.get_peaks()
    try:
        if hasattr(spectrum, 'get_peaks'):
            peaks3 = spectrum.get_peaks()
            print(f"  spectrum.get_peaks() -> {type(peaks3)}, length: {len(peaks3) if hasattr(peaks3, '__len__') else 'N/A'}")
    except Exception as e:
        print(f"  spectrum.get_peaks() failed: {e}")
    
    # Method 4: Check for centroided vs profile data
    try:
        if hasattr(spectrum, 'centroided'):
            print(f"  spectrum.centroided: {spectrum.centroided}")
    except:
        pass
    
    if scan_count >= 3:
        break

print("\n=== Summary ===")
print("If no peaks were found, the file might:")
print("  1. Use a different attribute name")
print("  2. Require centroided data")
print("  3. Have peaks stored in a different format")

