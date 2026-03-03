import grpc
import os
import random
import pandas as pd
from typing import List, Dict, Any, Optional
from dataclasses import dataclass
from .parser import Variant as VCFVariant

from alphagenome.models import dna_client, variant_scorers
from alphagenome.data import genome

@dataclass
class VariantScore:
    variant: VCFVariant
    score: float
    regulatory_impact: str
    molecular_property: str = "Unknown"
    details: str = "."
    regulatory_class: str = "Unknown"
    normalized_score: float = 0.0
    annotation: Dict[str, Any] = None

class AlphaGenomeClient:
    def __init__(self, api_key: str, endpoint: str = "gdmscience.googleapis.com:443"):
        self.api_key = api_key
        
        # Set up gRPC channel
        channel_creds = grpc.ssl_channel_credentials()
        self.channel = grpc.secure_channel(endpoint, channel_creds)
        self.metadata = (('x-goog-api-key', self.api_key),)
        
        # Initialize client
        self.client = dna_client.DnaClient(
            channel=self.channel,
            metadata=self.metadata
        )
        
        # Sequence length configuration
        self.seq_len = 16384 # 16KB supported length

    def predict(self, variants: List[VCFVariant], annotations: Dict[str, Any] = None) -> List[VariantScore]:
        results = []
        if not variants:
            return results
        
        if annotations is None:
            annotations = {}

        print(f"Processing {len(variants)} variants with AlphaGenome API...")
        
        total = len(variants)
        for i, v in enumerate(variants):
            if i % 10 == 0 or i == total - 1:
                print(f"\rAlphaGenome prediction: {i+1}/{total}...", end="", flush=True)
                
            try:
                # Construct Genome Objects
                # VCF pos is 1-based. Interval is 0-based.
                # Center the interval around the variant position
                center_pos = v.pos - 1 # 0-based variant position
                half_len = self.seq_len // 2
                start = center_pos - half_len
                end = center_pos + half_len
                
                # Check for negative start (basic truncation, though model needs fixed length)
                # DnaClient validates length strictly. If < 0, we can't easily fix without padding context.
                # For this tool, we assume positions are far enough from 0 or handle error.
                if start < 0:
                    print(f"Skipping variant at {v.chrom}:{v.pos} (too close to start)")
                    continue

                # Normalize chromosome name
                chrom = v.chrom
                if not chrom.startswith('chr'):
                    chrom = f'chr{chrom}'

                interval = genome.Interval(chrom, start, end)
                
                # Construct Variant Object
                # Check if chr prefix is needed. parser output v.chrom might differ.
                # genome.Interval expects simple chrom names usually, or consistent with model.
                # Model usually supports 'chr1' etc.
                ag_variant = genome.Variant(
                    chromosome=chrom,
                    position=v.pos,
                    reference_bases=v.ref,
                    alternate_bases=v.alt
                )
                
                # Get predictions
                # Use recommended scorers for Homo Sapiens
                scorers = variant_scorers.get_recommended_scorers(dna_client.Organism.HOMO_SAPIENS)
                
                # Call API
                # Note: score_variant returns List[AnnData]
                outputs = self.client.score_variant(
                    interval=interval,
                    variant=ag_variant,
                    variant_scorers=scorers
                )
                
                # Process outputs to find most significant impact
                df = variant_scorers.tidy_scores(outputs)
                
                # Lookup annotation
                # Use str(v) as key to match annotator.py
                ann_key = str(v)
                ann_data = annotations.get(ann_key, {})

                if not df.empty and 'raw_score' in df.columns:
                    # Sort by absolute score to find max impact
                    df['abs_score'] = df['raw_score'].abs()
                    top_hit = df.sort_values('abs_score', ascending=False).iloc[0]
                    
                    score_val = float(top_hit['raw_score'])
                    output_type = top_hit.get('output_type', 'Unknown')
                    track_name = top_hit.get('track_name', 'unknown')
                    
                    # Clean up details using regex or string splitting if needed
                    # Example track_name: "CL:0000540 Histone ChIP-seq H3K4me1" -> "Histone ChIP-seq H3K4me1"
                    clean_details = track_name
                    if ':' in track_name:
                         # Split by first space to remove ontology ID if present
                         parts = track_name.split(' ', 1)
                         if len(parts) > 1:
                             clean_details = parts[1]

                    results.append(VariantScore(
                        variant=v,
                        score=score_val,
                        regulatory_impact="Pending", # Will be calculated globally
                        regulatory_class="Pending",
                        molecular_property=output_type,
                        details=f"{output_type}: {clean_details}",
                        normalized_score=0.0,
                        annotation=ann_data
                    ))
                else:
                     results.append(VariantScore(
                        variant=v,
                        score=0.0,
                        regulatory_impact="Neutral",
                        regulatory_class="Unclassified",
                        molecular_property="None",
                        details="No scores returned",
                        normalized_score=0.0,
                        annotation=ann_data
                    ))
                    
            except ValueError as ve:
                print(f"Validation Error skipping {v.chrom}:{v.pos}: {ve}")
                results.append(VariantScore(variant=v, score=0.0, regulatory_impact="Neutral", molecular_property="Error", details=f"Invalid variant: {ve}", annotation=annotations.get(str(v), {})))
            except grpc.RpcError as rpc_e:
                 print(f"API Error skipping {v.chrom}:{v.pos}: {rpc_e.details()}")
                 results.append(VariantScore(variant=v, score=0.0, regulatory_impact="Neutral", molecular_property="Error", details=f"API Error: {rpc_e.details()}", annotation=annotations.get(str(v), {})))
            except Exception as e:
                print(f"\nError processing {v.chrom}:{v.pos}: {e}")
                results.append(VariantScore(variant=v, score=0.0, regulatory_impact="Neutral", molecular_property="Error", details=f"Unknown Error", annotation=annotations.get(str(v), {})))
        
        print("\nAlphaGenome processing complete.")
        # Calculate dynamic impacts
        return self.calculate_impacts(results)
    
    def calculate_impacts(self, scores: List[VariantScore]) -> List[VariantScore]:
        if not scores:
            return scores
            
        abs_scores = [abs(s.score) for s in scores]
        try:
            import numpy as np
            mean_score = np.mean(abs_scores)
            std_score = np.std(abs_scores)
            
            p99 = np.percentile(abs_scores, 99)
            p90 = np.percentile(abs_scores, 90)
            p75 = np.percentile(abs_scores, 75)
        except ImportError:
            # Fallback if numpy not available (though it should be)
            sorted_scores = sorted(abs_scores)
            n = len(sorted_scores)
            mean_score = sum(abs_scores) / n if n > 0 else 0
            # std dev approximation
            variance = sum((x - mean_score) ** 2 for x in abs_scores) / n if n > 0 else 0
            std_score = variance ** 0.5
            
            p99 = sorted_scores[int(n * 0.99)] if n > 0 else 0
            p90 = sorted_scores[int(n * 0.90)] if n > 0 else 0
            p75 = sorted_scores[int(n * 0.75)] if n > 0 else 0
            
        print(f"Impact Stats | Mean: {mean_score:.2f} | Std: {std_score:.2f}")
        print(f"Impact Thresholds | High (99%): {p99:.2f} | Medium (90%): {p90:.2f} | Low (75%): {p75:.2f}")

        for s in scores:
            abs_s = abs(s.score)
            
            # Z-Score Normalization
            # Avoid division by zero
            if std_score > 0:
                s.normalized_score = (abs_s - mean_score) / std_score
            else:
                s.normalized_score = 0.0
            
            # Impact Classification using Percentiles (robust for batches)
            if abs_s >= p99 and abs_s > 0:
                s.regulatory_impact = "High"
            elif abs_s >= p90 and abs_s > 0:
                s.regulatory_impact = "Medium"
            elif abs_s >= p75 and abs_s > 0:
                s.regulatory_impact = "Low"
            else:
                s.regulatory_impact = "Neutral"

            # Regulatory Classification
            # 1. TSS Distance -> Promoter
            is_promoter = False
            tss_val = s.annotation.get("tss_distance", ".")
            try:
                dist = int(float(tss_val)) # Handle "200.0" or "200"
                if abs(dist) <= 2000:
                    is_promoter = True
            except (ValueError, TypeError):
                pass
            
            context = s.annotation.get("context", "").lower()
            
            if is_promoter:
                s.regulatory_class = "Promoter"
            elif "enhancer" in context:
                s.regulatory_class = "Enhancer"
            elif s.regulatory_impact in ["High", "Medium"] and ("intergenic" in context or "intron" in context):
                 # Putative Enhancer
                 s.regulatory_class = "Putative Enhancer"
            elif context and context != ".":
                # Capitalize first letter
                s.regulatory_class = context.capitalize()
            else:
                s.regulatory_class = "Unclassified"

        return scores

class MockAlphaGenomeClient:
    def predict(self, variants: List[VCFVariant], annotations: Dict[str, Any] = None) -> List[VariantScore]:
        results = []
        if annotations is None:
            annotations = {}
            
        # Generate realistic-looking raw scores (e.g. 0 to 200,000)
        
        for v in variants:
            # Random score with some outliers
            base_score = random.expovariate(0.0001) # Exponential distribution for realistic heavy tail
            score = base_score if random.random() > 0.5 else -base_score
            
            # Mock annotation lookup
            ann_key = str(v)
            # Create a shallow copy to safely inject mock data without mutating original
            ann_data = dict(annotations.get(ann_key, {}))
            
            if ann_data.get("tss_distance", ".") == ".":
                ann_data["tss_distance"] = str(random.randint(-5000, 5000))
            if ann_data.get("conservation", ".") == ".":
                ann_data["conservation"] = f"PhyloP:{random.uniform(-1, 5):.2f} | PhastCons:{random.uniform(0, 1):.2f}"
            if ann_data.get("eqtl", ".") == ".":
                ann_data["eqtl"] = f"eQTL: {random.randint(1, 15)} tissues"
            
            results.append(VariantScore(
                variant=v,
                score=score,
                regulatory_impact="Pending",
                molecular_property="Gene Expression",
                details=f"Mock: Random Effect on Gene_{random.randint(1,100)}",
                annotation=ann_data
            ))
        
        # Reuse logic from real client for consistency
        client = AlphaGenomeClient(api_key="mock")
        return client.calculate_impacts(results)
