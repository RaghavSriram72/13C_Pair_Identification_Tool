#!/usr/bin/env python3
"""
Diagnostic script to investigate why 13C pairs aren't being found.
"""

import sys
import numpy as np

try:
    import pymzml
except ImportError:
    print("ERROR: pymzml package is not installed.")
    sys.exit(1)

C13_MASS_DIFF = 1.0033548378

def diagnose_mzml(input_file: str, num_scans: int = 10):
    """Diagnose the mzML file to understand the data structure."""
    
    print(f"Reading mzML file: {input_file}\n")
    run = pymzml.run.Reader(input_file)
    
    scan_count = 0
    total_peaks = 0
    scans_with_peaks = 0
    peak_examples = []
    mz_ranges = []
    intensity_ranges = []
    
    # Collect sample data
    for spectrum in run:
        scan_count += 1
        
        # Get peaks
        try:
            if callable(spectrum.peaks):
                peaks_data = spectrum.peaks()
            else:
                peaks_data = spectrum.peaks
            
            if peaks_data is not None and len(peaks_data) > 0:
                peaks = np.array(peaks_data)
                scans_with_peaks += 1
                total_peaks += len(peaks)
                
                # Store first few examples
                if len(peak_examples) < num_scans and len(peaks) > 0:
                    peak_examples.append({
                        'scan': scan_count,
                        'peaks': peaks[:min(20, len(peaks))],  # First 20 peaks
                        'total_peaks': len(peaks)
                    })
                    mz_ranges.append((peaks[:, 0].min(), peaks[:, 0].max()))
                    intensity_ranges.append((peaks[:, 1].min(), peaks[:, 1].max()))
        except Exception as e:
            pass
        
        if scan_count >= 100:  # Check first 100 scans
            break
    
    print(f"=== DIAGNOSTIC RESULTS ===\n")
    print(f"Scans examined: {scan_count}")
    print(f"Scans with peaks: {scans_with_peaks}")
    print(f"Total peaks found: {total_peaks}")
    print(f"Average peaks per scan: {total_peaks / scans_with_peaks if scans_with_peaks > 0 else 0:.1f}\n")
    
    if len(peak_examples) > 0:
        print("=== SAMPLE PEAK DATA ===\n")
        for i, example in enumerate(peak_examples[:5]):  # Show first 5 examples
            print(f"Scan {example['scan']} ({example['total_peaks']} total peaks):")
            print(f"  First 10 peaks (m/z, intensity):")
            for j, peak in enumerate(example['peaks'][:10]):
                print(f"    {peak[0]:.6f}, {peak[1]:.2f}")
            print()
        
        print("=== M/Z AND INTENSITY RANGES ===\n")
        all_mz = np.concatenate([ex['peaks'][:, 0] for ex in peak_examples])
        all_intensity = np.concatenate([ex['peaks'][:, 1] for ex in peak_examples])
        print(f"m/z range: {all_mz.min():.4f} - {all_mz.max():.4f}")
        print(f"Intensity range: {all_intensity.min():.2e} - {all_intensity.max():.2e}")
        print(f"Median intensity: {np.median(all_intensity):.2e}\n")
        
        # Now test for potential 13C pairs
        print("=== TESTING FOR 13C PAIRS ===\n")
        print(f"Looking for peaks separated by {C13_MASS_DIFF:.6f} Da (13C mass difference)")
        print(f"Testing with tolerance: 0.01 Da\n")
        
        pairs_found = 0
        for example in peak_examples[:5]:
            peaks = example['peaks']
            if len(peaks) < 2:
                continue
            
            # Sort by m/z
            sorted_indices = np.argsort(peaks[:, 0])
            sorted_peaks = peaks[sorted_indices]
            
            # Look for pairs
            for i in range(len(sorted_peaks)):
                mz1 = sorted_peaks[i, 0]
                intensity1 = sorted_peaks[i, 1]
                
                # Check for peaks at mz1 + C13_MASS_DIFF
                expected_mz = mz1 + C13_MASS_DIFF
                mz_diffs = np.abs(sorted_peaks[:, 0] - expected_mz)
                matches = np.where(mz_diffs <= 0.01)[0]  # 0.01 Da tolerance
                
                for match_idx in matches:
                    if match_idx != i:
                        mz2 = sorted_peaks[match_idx, 0]
                        intensity2 = sorted_peaks[match_idx, 1]
                        actual_diff = mz2 - mz1
                        pairs_found += 1
                        print(f"  Scan {example['scan']}: Found potential pair!")
                        print(f"    Peak 1: m/z={mz1:.6f}, intensity={intensity1:.2f}")
                        print(f"    Peak 2: m/z={mz2:.6f}, intensity={intensity2:.2f}")
                        print(f"    Difference: {actual_diff:.6f} Da (expected: {C13_MASS_DIFF:.6f})")
                        print()
        
        if pairs_found == 0:
            print("  No pairs found in sample scans with 0.01 Da tolerance.")
            print("\n  Testing with larger tolerance (0.1 Da)...\n")
            
            pairs_found_large = 0
            for example in peak_examples[:5]:
                peaks = example['peaks']
                if len(peaks) < 2:
                    continue
                
                sorted_indices = np.argsort(peaks[:, 0])
                sorted_peaks = peaks[sorted_indices]
                
                for i in range(len(sorted_peaks)):
                    mz1 = sorted_peaks[i, 0]
                    intensity1 = sorted_peaks[i, 1]
                    
                    expected_mz = mz1 + C13_MASS_DIFF
                    mz_diffs = np.abs(sorted_peaks[:, 0] - expected_mz)
                    matches = np.where(mz_diffs <= 0.1)[0]  # 0.1 Da tolerance
                    
                    for match_idx in matches:
                        if match_idx != i:
                            mz2 = sorted_peaks[match_idx, 0]
                            intensity2 = sorted_peaks[match_idx, 1]
                            actual_diff = mz2 - mz1
                            pairs_found_large += 1
                            if pairs_found_large <= 5:  # Show first 5
                                print(f"  Scan {example['scan']}: Found pair (0.1 Da tolerance)")
                                print(f"    Peak 1: m/z={mz1:.6f}, intensity={intensity1:.2f}")
                                print(f"    Peak 2: m/z={mz2:.6f}, intensity={intensity2:.2f}")
                                print(f"    Difference: {actual_diff:.6f} Da")
                                print()
            
            if pairs_found_large == 0:
                print("  Still no pairs found even with 0.1 Da tolerance.")
                print("\n  Checking for any peaks with ~1 Da spacing...\n")
                
                # Check for any peaks separated by approximately 1 Da
                for example in peak_examples[:3]:
                    peaks = example['peaks']
                    if len(peaks) < 2:
                        continue
                    
                    sorted_indices = np.argsort(peaks[:, 0])
                    sorted_peaks = peaks[sorted_indices]
                    
                    # Calculate all pairwise differences
                    for i in range(min(10, len(sorted_peaks))):  # Check first 10
                        mz1 = sorted_peaks[i, 0]
                        for j in range(i+1, min(i+20, len(sorted_peaks))):  # Check next 20
                            mz2 = sorted_peaks[j, 0]
                            diff = mz2 - mz1
                            
                            # If difference is between 0.5 and 2.0 Da, it might be relevant
                            if 0.5 <= diff <= 2.0:
                                print(f"  Scan {example['scan']}: Peaks with {diff:.6f} Da spacing")
                                print(f"    Peak 1: m/z={mz1:.6f}, intensity={sorted_peaks[i, 1]:.2f}")
                                print(f"    Peak 2: m/z={mz2:.6f}, intensity={sorted_peaks[j, 1]:.2f}")
                                print()
                                break  # Only show first one per scan

if __name__ == '__main__':
    if len(sys.argv) < 2:
        print("Usage: python diagnose_peaks.py <mzML_file>")
        sys.exit(1)
    
    diagnose_mzml(sys.argv[1])

