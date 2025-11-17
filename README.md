# 13C Peak Identification

A Python tool for identifying pairs of 'natural isotopic abundance' and '13C enriched' peaks in mass spectrometry mzML files.

This script processes mass spectrometry data to detect 13C-labeled molecules by finding peak pairs that differ by the characteristic 13C mass shift (~1.003 Da).

## Overview

The script processes mzML files and identifies peak pairs where:
- One peak represents the natural isotopic abundance (12C)
- Another peak represents a 13C enriched version
- The mass difference between them is approximately 1.003 Da (or multiples for multiple 13C atoms)

## Installation

1. Install Python 3.7 or higher
2. Install required packages:
   ```bash
   pip install -r requirements.txt
   ```
   
   Or install manually:
   ```bash
   pip install pymzml numpy
   ```

## Usage

### Basic Usage

Process the mzML file with default parameters:
```bash
python identify_13c_peaks.py 250912_staff_CAD_C8-1.mzML
```

This will create an output file: `250912_staff_CAD_C8-1_13c_pairs.csv`

### Advanced Usage

Specify custom output file:
```bash
python identify_13c_peaks.py 250912_staff_CAD_C8-1.mzML -o results.csv
```

Adjust parameters:
```bash
python identify_13c_peaks.py 250912_staff_CAD_C8-1.mzML \
    --min-intensity 5000 \
    --mass-tolerance 0.005 \
    --max-13c 5
```

### Command Line Options

- `input_file`: Path to input mzML file (required)
- `-o, --output`: Output CSV file path (optional, auto-generated if not provided)
- `--mass-tolerance`: Mass tolerance for matching peaks in Da (default: 0.01)
- `--min-intensity`: Minimum intensity threshold (default: 1000)
- `--max-13c`: Maximum number of 13C atoms to search for (default: 10)

## Output Format

The output CSV file contains the following columns:

- `scan_id`: Scan identifier from the mzML file
- `scan_time_minutes`: Retention time in minutes
- `natural_mz`: m/z value of the natural isotopic abundance peak
- `natural_intensity`: Intensity of the natural peak
- `c13_mz`: m/z value of the 13C enriched peak
- `c13_intensity`: Intensity of the 13C enriched peak
- `n_13c_atoms`: Number of 13C atoms (1, 2, 3, etc.)
- `mz_difference`: Actual mass difference between the peaks (Da)
- `intensity_ratio`: Ratio of 13C intensity to natural intensity

## How It Works

1. The script reads the mzML file using the `pymzml` library
2. For each scan/spectrum:
   - Extracts all peaks (m/z and intensity values)
   - Filters peaks by minimum intensity threshold
   - For each peak, searches for potential 13C enriched partners
   - Matches peaks that differ by approximately n × 1.003 Da (where n is the number of 13C atoms)
3. All identified pairs are written to a CSV file

## Notes

- The mass difference between 12C and 13C is approximately 1.0033548378 Da
- The script searches for pairs with 1 to 10 13C atoms by default
- Peaks are matched within a specified mass tolerance (default: 0.01 Da)
- Only peaks above the minimum intensity threshold are considered

## Troubleshooting

If no pairs are found:
- Try lowering the `--min-intensity` threshold
- Try increasing the `--mass-tolerance`
- Try increasing `--max-13c` to search for more 13C atoms
- Check that your mzML file contains valid mass spectrometry data

If you encounter import errors:
- Make sure `pymzml` and `numpy` are installed: `pip install pymzml numpy`

