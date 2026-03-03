import os
from datetime import datetime
from jinja2 import Environment, FileSystemLoader
from typing import List
from .client import VariantScore

def format_allele(seq: str) -> str:
    if len(seq) <= 5:
        return seq
    return f"{seq[:3]}...[{len(seq)}bp]"

class ReportGenerator:
    def __init__(self, template_dir: str = None):
        if template_dir is None:
            template_dir = os.path.join(os.path.dirname(__file__), 'templates')
        self.env = Environment(loader=FileSystemLoader(template_dir))
        self.env.filters['format_allele'] = format_allele
        self.template = self.env.get_template('report.html')

    def generate(self, variants: List[VariantScore], output_path: str):
        # Sort variants by impact (High > Medium > Low > Neutral) then score descending
        impact_order = {"High": 3, "Medium": 2, "Low": 1, "Neutral": 0, "Pending": -1}
        sorted_variants = sorted(
            variants, 
            key=lambda x: (impact_order.get(x.regulatory_impact, -1), abs(x.score)), 
            reverse=True
        )
        
        impact_counts = {
            "High": sum(1 for v in sorted_variants if v.regulatory_impact == "High"),
            "Medium": sum(1 for v in sorted_variants if v.regulatory_impact == "Medium"),
            "Low": sum(1 for v in sorted_variants if v.regulatory_impact == "Low"),
            "Neutral": sum(1 for v in sorted_variants if v.regulatory_impact == "Neutral")
        }
        
        html_content = self.template.render(
            variants=sorted_variants,
            stats=impact_counts,
            total_variants=len(sorted_variants),
            generated_at=datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        )
        
        with open(output_path, 'w') as f:
            f.write(html_content)
        print(f"Report generated at {output_path}")
