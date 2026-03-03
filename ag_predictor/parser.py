import re
from dataclasses import dataclass
from typing import List, Optional

@dataclass
class Variant:
    chrom: str
    pos: int
    id: str
    ref: str
    alt: str
    info: str

    def __str__(self):
        return f"{self.chrom}:{self.pos}:{self.ref}:{self.alt}"

class VCFParser:
    def parse(self, filepath: str) -> List[Variant]:
        variants = []
        with open(filepath, 'r') as f:
            for line in f:
                if line.startswith('#'):
                    continue
                
                parts = line.strip().split('\t')
                if len(parts) >= 5:
                    chrom = parts[0]
                    try:
                        pos = int(parts[1])
                    except ValueError:
                        continue # Skip invalid positions
                    
                    id_ = parts[2] if len(parts) > 2 else '.'
                    ref = parts[3] if len(parts) > 3 else '.'
                    alt = parts[4] if len(parts) > 4 else '.'
                    info = parts[7] if len(parts) > 7 else '.'
                    
                    # Filter invalid variants right at the start
                    if ref == '.' or alt == '.':
                        continue # Skip variants with missing REF or ALT
                    
                    # Ensure bases only contain ACGTN (simple check, model is stricter)
                    valid_bases = set('ACGTNacgtn')
                    if not all(b in valid_bases for b in ref) or not all(b in valid_bases for b in alt):
                         continue
                         
                    # Filter exceptionally large indels (>5000bp) to prevent model sequence overflow
                    if len(ref) > 5000 or len(alt) > 5000:
                         continue
                    
                    variants.append(Variant(chrom, pos, id_, ref, alt, info))
        return variants
