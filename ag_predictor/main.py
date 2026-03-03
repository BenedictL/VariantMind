import argparse
import os
import sys
from .parser import VCFParser
from .client import AlphaGenomeClient, MockAlphaGenomeClient
from .report import ReportGenerator

def main():
    parser = argparse.ArgumentParser(description="AlphaGenome Variant Effect Predictor")
    parser.add_argument("--input", "-i", required=True, help="Path to input VCF file")
    parser.add_argument("--output", "-o", default="report.html", help="Path to output HTML report")
    parser.add_argument("--api-key", "-k", help="AlphaGenome API Key (or set ALPHAGENOME_API_KEY env var)")
    parser.add_argument("--mock", action="store_true", help="Use mock data for demonstration")

    args = parser.parse_args()

    # 1. Parse VCF
    print(f"Parsing VCF file: {args.input}")
    if not os.path.exists(args.input):
        print(f"Error: Input file {args.input} not found.")
        sys.exit(1)

    vcf_parser = VCFParser()
    variants = vcf_parser.parse(args.input)
    print(f"Found {len(variants)} variants.")

    # 2. Get Annotations
    try:
        from .annotator import VariantAnnotator
        annotator = VariantAnnotator()
        annotations = annotator.annotate(variants)
        print(f"Annotated {len(annotations)} unique variants.")
    except Exception as e:
        print(f"Annotation failed: {e}")
        # import traceback
        # traceback.print_exc()
        annotations = {}

    # 3. Get Predictions
    if args.mock:
        print("Using Mock AlphaGenome Client...")
        client = MockAlphaGenomeClient()
    else:
        api_key = args.api_key or os.environ.get("ALPHAGENOME_API_KEY")
        if not api_key:
            print("Error: API Key required. Provide --api-key or set ALPHAGENOME_API_KEY.")
            sys.exit(1)
        client = AlphaGenomeClient(api_key=api_key)

    print("Querying AlphaGenome...")
    scores = client.predict(variants, annotations=annotations)

    # 3. Generate Report
    print(f"Generating report to: {args.output}")
    report_gen = ReportGenerator()
    report_gen.generate(scores, args.output)
    print("Done!")

if __name__ == "__main__":
    main()
