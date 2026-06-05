import sys
import os
import argparse
import pandas as pd

current_dir = os.path.dirname(os.path.abspath(__file__))
lib_dir = os.path.join(current_dir, 'lib')
sys.path.append(lib_dir)

import Stubbs_clock as Snew

# try:
#     import Stubbs_clock as Snew
# except ImportError:
#     print(f"Error: Could not import 'Stubbs_clock' from {lib_dir}")
#     sys.exit(1)

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', required=True, help='Input CSV matrix')
    parser.add_argument('--out_dir', required=True, help='Output directory')

    parser.add_argument('--clock', required=True, help='Stubbsclock.csv path')
    parser.add_argument('--mean', required=True, help='Global means CSV path')
    parser.add_argument('--std', required=True, help='Global stds CSV path')
    
    args = parser.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)

    print("--- Running Stubbs Clock ---")
    try:
        results = Snew.stubbs_age_prediction(
            input_file=args.input,
            output_dir=args.out_dir,
            clock_file=args.clock,
            mean_file=args.mean,
            std_file=args.std,
            save_plot=True,
            verbose=True
        )
        if results is not None and 'Predicted_Age_Months' in results:
            avg_age = results['Predicted_Age_Months'].mean()
            print(f"Stubbs prediction finished. Avg Age: {avg_age:.2f} months")
    except Exception as e:
        print(f"Error: {e}")
        import traceback
        traceback.print_exc()
        sys.exit(1)

if __name__ == "__main__":
    main()