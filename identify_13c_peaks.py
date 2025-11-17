#!/usr/bin/env python3
"""
Python script to identify 13C peak pairs in mzML mass spectrometry files.

This script identifies pairs of 'natural isotopic abundance' and '13C enriched' peaks
in mass spectra.
"""

import sys
import os
import csv
import numpy as np
from typing import List, Tuple, Optional

try:
    import pymzml
except ImportError:
    print("ERROR: pymzml package is not installed.")
    print("Please install it using: pip install pymzml")
    sys.exit(1)


# Constants
C13_MASS_DIFF = 1.0033548378  # Mass difference between 12C and 13C (Da)
MASS_TOLERANCE = 0.005 # Mass tolerance for matching peaks (Da)
MIN_INTENSITY = 5000  # Minimum intensity threshold for peaks
MAX_13C_ATOMS = 10  # Maximum number of 13C atoms to search for


def find_13c_pairs(peaks: np.ndarray, 
                   mass_tolerance: float = MASS_TOLERANCE,
                   min_intensity: float = MIN_INTENSITY,
                   max_13c: int = MAX_13C_ATOMS) -> List[Tuple]:
    """
    Find pairs of natural isotopic abundance and 13C enriched peaks.
    
    Parameters:
    -----------
    peaks : np.ndarray
        Array of peaks with shape (n_peaks, 2) where columns are [m/z, intensity]
    mass_tolerance : float
        Mass tolerance for matching peaks (Da)
    min_intensity : float
        Minimum intensity threshold
    max_13c : int
        Maximum number of 13C atoms to search for
    
    Returns:
    --------
    List of tuples: [(natural_mz, natural_intensity, c13_mz, c13_intensity, n_13c, mz_diff), ...]
    """
    pairs = []
    
    if len(peaks) < 2:
        return pairs
    
    # Filter peaks by minimum intensity
    filtered_peaks = peaks[peaks[:, 1] >= min_intensity]
    
    if len(filtered_peaks) < 2:
        return pairs
    
    # Sort by m/z for efficient searching
    sorted_indices = np.argsort(filtered_peaks[:, 0])
    sorted_peaks = filtered_peaks[sorted_indices]
    
    # For each peak, look for potential 13C enriched partners
    for i in range(len(sorted_peaks)):
        natural_mz = sorted_peaks[i, 0]
        natural_intensity = sorted_peaks[i, 1]
        
        # Search for peaks that could be 13C enriched versions
        # Check for 1 to max_13c 13C atoms
        for n_13c in range(1, max_13c + 1):
            expected_mz = natural_mz + (n_13c * C13_MASS_DIFF)
            
            # Find peaks within tolerance
            mz_diff = np.abs(sorted_peaks[:, 0] - expected_mz)
            matches = np.where(mz_diff <= mass_tolerance)[0]
            
            for match_idx in matches:
                if match_idx != i:  # Don't match peak with itself
                    c13_mz = sorted_peaks[match_idx, 0]
                    c13_intensity = sorted_peaks[match_idx, 1]
                    actual_mz_diff = c13_mz - natural_mz
                    
                    pairs.append((
                        natural_mz,
                        natural_intensity,
                        c13_mz,
                        c13_intensity,
                        n_13c,
                        actual_mz_diff
                    ))
    
    return pairs


def process_mzml_file(input_file: str, 
                      output_file: Optional[str] = None,
                      mass_tolerance: float = MASS_TOLERANCE,
                      min_intensity: float = MIN_INTENSITY,
                      max_13c: int = MAX_13C_ATOMS) -> List[dict]:
    """
    Process mzML file and identify 13C peak pairs.
    
    Parameters:
    -----------
    input_file : str
        Path to input mzML file
    output_file : str, optional
        Path to output CSV file. If None, auto-generates from input filename.
    mass_tolerance : float
        Mass tolerance for matching peaks (Da)
    min_intensity : float
        Minimum intensity threshold
    max_13c : int
        Maximum number of 13C atoms to search for
    
    Returns:
    --------
    List of dictionaries containing identified pairs
    """
    # Check if input file exists
    if not os.path.exists(input_file):
        raise FileNotFoundError(f"Input file does not exist: {input_file}")
    
    # Set default output filename if not provided
    if output_file is None:
        base_name = os.path.splitext(input_file)[0]
        output_file = f"{base_name}_13c_pairs.csv"
    
    print(f"Reading mzML file: {input_file}")
    
    # Open mzML file
    run = pymzml.run.Reader(input_file)
    
    all_results = []
    scan_count = 0
    
    # Process each spectrum
    for spectrum in run:
        scan_count += 1
        scan_id = getattr(spectrum, 'ID', scan_count)
        
        # Get scan time (retention time) in minutes
        try:
            scan_time = spectrum.scan_time_in_minutes()
        except (AttributeError, TypeError):
            # Fallback: try to get RT in seconds and convert
            try:
                rt_seconds = spectrum.get('MS:1000016')  # retention time in seconds
                scan_time = rt_seconds / 60.0 if rt_seconds is not None else None
            except:
                scan_time = None
        
        # Get peaks (m/z and intensity)
        # pymzml stores peaks in separate arrays: spectrum.mz and spectrum.i
        peaks = None
        try:
            # Try to get m/z and intensity arrays
            if hasattr(spectrum, 'mz') and hasattr(spectrum, 'i'):
                mz_array = spectrum.mz
                i_array = spectrum.i
                
                if mz_array is not None and i_array is not None:
                    if len(mz_array) > 0 and len(mz_array) == len(i_array):
                        # Combine into array of [m/z, intensity] pairs
                        peaks = np.column_stack((mz_array, i_array))
            else:
                # Fallback: try peaks() method with peak_type argument
                try:
                    if callable(spectrum.peaks):
                        peaks_data = spectrum.peaks('centroided')  # or 'raw'
                        if peaks_data is not None and len(peaks_data) > 0:
                            peaks = np.array(peaks_data)
                except:
                    pass
        except (AttributeError, TypeError, ValueError) as e:
            # If peaks can't be accessed, skip this spectrum
            peaks = None
        
        if peaks is not None:
            
            # Find 13C pairs in this scan
            pairs = find_13c_pairs(peaks, mass_tolerance, min_intensity, max_13c)
            
            # Add results for each pair found
            for pair in pairs:
                natural_mz, natural_intensity, c13_mz, c13_intensity, n_13c, mz_diff = pair
                
                result = {
                    'scan_id': scan_id,
                    'scan_time_minutes': scan_time if scan_time is not None else '',
                    'natural_mz': round(natural_mz, 6),
                    'natural_intensity': round(natural_intensity, 2),
                    'c13_mz': round(c13_mz, 6),
                    'c13_intensity': round(c13_intensity, 2),
                    'n_13c_atoms': n_13c,
                    'mz_difference': round(mz_diff, 6),
                    'intensity_ratio': round(c13_intensity / natural_intensity, 4) if natural_intensity > 0 else 0.0
                }
                all_results.append(result)
        
        # Progress indicator
        if scan_count % 100 == 0:
            print(f"Processed {scan_count} scans, found {len(all_results)} pairs so far...")
    
    print(f"\nProcessing complete!")
    print(f"Total scans processed: {scan_count}")
    print(f"Total 13C pairs identified: {len(all_results)}")
    
    # Write results to CSV
    if len(all_results) > 0:
        fieldnames = [
            'scan_id',
            'scan_time_minutes',
            'natural_mz',
            'natural_intensity',
            'c13_mz',
            'c13_intensity',
            'n_13c_atoms',
            'mz_difference',
            'intensity_ratio'
        ]
        
        with open(output_file, 'w', newline='') as csvfile:
            writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(all_results)
        
        print(f"Results saved to: {output_file}")
        
        # Print summary statistics
        print("\nSummary Statistics:")
        print(f"  m/z range (natural): {min(r['natural_mz'] for r in all_results):.4f} - {max(r['natural_mz'] for r in all_results):.4f}")
        print(f"  Scan time range: {min(r['scan_time_minutes'] for r in all_results):.2f} - {max(r['scan_time_minutes'] for r in all_results):.2f} minutes")
        print(f"  Intensity range (natural): {min(r['natural_intensity'] for r in all_results):.2e} - {max(r['natural_intensity'] for r in all_results):.2e}")
        print(f"  Average m/z difference: {np.mean([r['mz_difference'] for r in all_results]):.4f} Da")
    else:
        print("No 13C pairs found meeting the criteria.")
        print("You may want to adjust:")
        print(f"  - Minimum intensity threshold (current: {min_intensity})")
        print(f"  - Mass tolerance (current: {mass_tolerance} Da)")
        print(f"  - Maximum 13C atoms (current: {max_13c})")
    
    return all_results


def main():
    """Main function to run the script."""
    import argparse
    
    parser = argparse.ArgumentParser(
        description='Identify 13C peak pairs in mzML mass spectrometry files',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  python identify_13c_peaks.py 250912_staff_CAD_C8-1.mzML
  python identify_13c_peaks.py input.mzML -o output.csv --min-intensity 5000
  python identify_13c_peaks.py input.mzML --mass-tolerance 0.005 --max-13c 5
        """
    )
    
    parser.add_argument('input_file', 
                       help='Input mzML file path')
    parser.add_argument('-o', '--output', 
                       dest='output_file',
                       help='Output CSV file path (default: auto-generated from input filename)')
    parser.add_argument('--mass-tolerance', 
                       type=float,
                       default=MASS_TOLERANCE,
                       help=f'Mass tolerance for matching peaks in Da (default: {MASS_TOLERANCE})')
    parser.add_argument('--min-intensity', 
                       type=float,
                       default=MIN_INTENSITY,
                       help=f'Minimum intensity threshold (default: {MIN_INTENSITY})')
    parser.add_argument('--max-13c', 
                       type=int,
                       default=MAX_13C_ATOMS,
                       help=f'Maximum number of 13C atoms to search for (default: {MAX_13C_ATOMS})')
    
    args = parser.parse_args()
    
    try:
        results = process_mzml_file(
            args.input_file,
            args.output_file,
            args.mass_tolerance,
            args.min_intensity,
            args.max_13c
        )
        
        return 0
    except Exception as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 1


if __name__ == '__main__':
    sys.exit(main())

