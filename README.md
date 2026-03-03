# AlphaGenome Variant Effect Predictor

A lightweight tool to predict the regulatory impact of human genetic variants using the AlphaGenome API.

## Features
- **VCF Parsing**: Supports standard VCF format.
- **AlphaGenome Integration**: Queries the API for variant effect scores (Molecular Properties, Regulatory Impact).
- **HTML Reporting**: Generates a clean, shareable HTML report with ranked candidates.
- **Mock Mode**: Includes a simulation mode for testing without an API key.

## Installation
Requires Python 3.8+ and the following packages:

```bash
pip install requests jinja2 alphagenome pandas grpcio
```

## Usage

### Basic Run (with API Key)
To use the real AlphaGenome API, you need a valid API key from Google Cloud with the AlphaGenome API enabled.

```bash
# Set your API key
set ALPHAGENOME_API_KEY=your_key_here

# Run the predictor
python -m ag_predictor.main --input data.vcf --output report.html
```

### Mock Run (Demo)
```bash
python -m ag_predictor.main --input test_data/sample.vcf --output report.html --mock
```

## Output
The tool generates an HTML report (`report.html` by default) containing a table of variants ranked by their predicted impact score, along with details on molecular properties and regulatory context.
