import sys
import os
import argparse
import pandas as pd

current_dir = os.path.dirname(os.path.abspath(__file__))
lib_dir = os.path.join(current_dir, 'lib')
sys.path.append(lib_dir)

try:
    from Thompson_clock import thompson_age_prediction
except ImportError:
    print(f"Error: Could not import 'Thompson_clock' from {lib_dir}")
    sys.exit(1)

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', required=True, help='Path to input CSV')
    parser.add_argument('--clock', required=True, help='Path to clock reference CSV')
    parser.add_argument('--out_dir', required=True, help='Output directory')
    args = parser.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)

    print("--- Running Thompson Clock ---")
    try:
        results = thompson_age_prediction(
            input_file=args.input,
            output_dir=args.out_dir,
            clock_file=args.clock,
            save_plot=True,
            verbose=True
        )
        print("Thompson prediction finished.")
    except Exception as e:
        print(f"Error: {e}")
        sys.exit(1)

if __name__ == "__main__":
    main()