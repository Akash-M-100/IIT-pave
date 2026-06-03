#!/usr/bin/env python
"""
Quick test to verify run.py works with corrected solver.
Simulates user input to test the complete pipeline.
"""

import sys
import os
from io import StringIO

# Create test input
test_input = """2
300
0.35
150
300
0.35
40
0.56
1
0
100
"""

# Replace stdin with test input
old_stdin = sys.stdin
sys.stdin = StringIO(test_input)

try:
    # Import and run main
    from run import main
    print("="*70)
    print("TESTING COMPLETE PIPELINE (run.py with corrected solver)")
    print("="*70)
    print()
    main()
except Exception as e:
    print(f"Error: {e}")
    import traceback
    traceback.print_exc()
finally:
    sys.stdin = old_stdin
