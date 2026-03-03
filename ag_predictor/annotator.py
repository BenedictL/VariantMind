import requests
import re
from typing import List, Dict, Any
from .parser import Variant

class VariantAnnotator:
    def __init__(self):
        self.api_url = "https://myvariant.info/v1/variant"
        # Fields to fetch from MyVariant.info
        self.fields = [
            "cadd.gene.genename",   # Gene Symbol (CADD)
            "cadd.dist_to_tss",     # TSS Distance
            "clinvar.rcv.clinical_significance", # ClinVar
            "clinvar.sig",          # ClinVar simple
            "gnomad_genome.af.af",  # gnomAD Allele Frequency
            "snpeff.ann.gene_name", # SnpEff Gene Name
            "snpeff.ann.gene_id",   # SnpEff Gene ID
            "snpeff.ann.transcript_id", # Transcript ID
            "snpeff.ann.effect",    # Molecular Effect (missense, intron, etc)
            "refseq",               # RefSeq Full
            "dbsnp.rsid",           # rsID verification
            # New Advanced Fields
            "dbnsfp",               # Conservation Full
            "gtex"                  # eQTL Full
        ]

    def annotate(self, variants: List[Variant]) -> Dict[str, Dict[str, Any]]:
        """
        Annotates a list of variants using MyVariant.info API, reinforcing with VCF INFO.
        Returns a dictionary mapping "chrom:pos:ref:alt" to annotation data.
        """
        if not variants:
            return {}

        annotation_map = {}
        variants_to_query = []
        
        # 1. Parse local VCF INFO first
        for v in variants:
            vid = str(v) # e.g. 17:43044295:G:A
            
            # Default empty
            ann = {
                "gene": ".",
                "clinvar": ".",
                "gnomad_af": ".",
                "rsid": ".",
                "tss_distance": ".",
                "conservation": ".",
                "eqtl": ".",
                "context": "."
            }
            
            # Extract from INFO string if present
            # Example INFO: GENEINFO=BRCA1:672;CLNSIG=Uncertain_significance
            if v.info and v.info != ".":
                # Gene
                # GENEINFO=BRCA1:672
                match_gene = re.search(r'GENEINFO=([^;]+)', v.info)
                if match_gene:
                    val = match_gene.group(1)
                    if ":" in val:
                        val = val.split(":")[0]
                    ann["gene"] = val
                
                # ClinVar
                match_clnsig = re.search(r'CLNSIG=([^;]+)', v.info)
                if match_clnsig:
                    # Clean up underscores
                    ann["clinvar"] = match_clnsig.group(1).replace("_", " ")

                # RSID from ID column (v.id) or INFO
                if v.id and v.id != ".":
                    ann["rsid"] = v.id
                else:
                     match_rs = re.search(r'RS=([0-9]+)', v.info)
                     if match_rs:
                         ann["rsid"] = "rs" + match_rs.group(1)
                
                # Context from MC (Molecular Consequence) if in VCF
                match_mc = re.search(r'MC=([^;]+)', v.info)
                if match_mc:
                     # SO:0001627|intron_variant -> intron_variant
                     mc_raw = match_mc.group(1)
                     # Take first part after pipe
                     if "|" in mc_raw:
                         ann["context"] = mc_raw.split("|")[1].split(",")[0].replace("_", " ")

            annotation_map[vid] = ann
            variants_to_query.append(v)

        # 2. Query API to fill gaps
        
        variant_ids = []
        # Map API query ID back to the internal annotation_map key (vid)
        api_id_to_internal_key = {} 
        
        for v in variants_to_query:
             # Ensure chr prefix for MyVariant query if needed
             chrom = v.chrom if v.chrom.startswith("chr") else f"chr{v.chrom}"
             api_id = f"{chrom}:g.{v.pos}{v.ref}>{v.alt}"
             
             internal_key = str(v)
             variant_ids.append(api_id)
             api_id_to_internal_key[api_id] = internal_key

        # Batch in chunks of 1000
        batch_size = 1000
        total_batches = (len(variant_ids) + batch_size - 1) // batch_size
        
        for batch_idx, i in enumerate(range(0, len(variant_ids), batch_size)):
            print(f"\rAnnotating batch {batch_idx + 1}/{total_batches}...", end="", flush=True)
            batch = variant_ids[i:i + batch_size]
            try:
                payload = {
                    "ids": ",".join(batch),
                    "fields": ",".join(self.fields),
                    "assembly": "hg38"
                }
                response = requests.post(self.api_url, data=payload)
                response.raise_for_status()
                data = response.json()
                
                for hit in data:
                    query = hit.get("query", "")
                    if "notfound" in hit:
                        continue
                    
                    # Map back to our internal ID
                    internal_id = api_id_to_internal_key.get(query)
                    if not internal_id or internal_id not in annotation_map:
                        continue
                        
                    current_ann = annotation_map[internal_id]
                    # Pass the variant position for TSS calc
                    # internal_id is "chrom:pos:ref:alt"
                    try:
                        var_pos = int(internal_id.split(':')[1])
                    except:
                        var_pos = 0

                    # Only overwrite if missing or "."
                    if current_ann["gene"] == ".":
                        val = self._get_gene(hit)
                        if val != ".": current_ann["gene"] = val
                    
                    if current_ann["clinvar"] == ".":
                        val = self._get_clinvar(hit)
                        if val != ".": current_ann["clinvar"] = val
                        
                    if current_ann["gnomad_af"] == ".":
                        val = self._get_gnomad(hit)
                        if val != ".": current_ann["gnomad_af"] = val

                    if current_ann["rsid"] == ".":
                         val = self._get_rsid(hit)
                         if val != ".": current_ann["rsid"] = val

                    if current_ann["tss_distance"] == ".":
                        val = self._get_tss(hit, var_pos)
                        if val != ".": current_ann["tss_distance"] = val
                        
                    # New Fields
                    if current_ann["conservation"] == ".":
                        current_ann["conservation"] = self._get_conservation(hit)
                        
                    if current_ann["eqtl"] == ".":
                        current_ann["eqtl"] = self._get_eqtl(hit)

                    # Update context if still missing
                    if current_ann["context"] == ".":
                        current_ann["context"] = self._get_context(hit)

                    annotation_map[internal_id] = current_ann
                    
            except Exception as e:
                print(f"\nAnnotation Warning: Batch failed: {e}")
        
        print("\nAnnotation complete.")
        return annotation_map

    def _get_context(self, hit: Dict) -> str:
        # snpeff.ann.effect
        if "snpeff" in hit:
            snpeff = hit["snpeff"]
            if isinstance(snpeff, dict) and "ann" in snpeff:
                anns = snpeff["ann"]
                if isinstance(anns, list) and anns:
                    return anns[0].get("effect", ".").replace("_", " ")
                elif isinstance(anns, dict):
                    return anns.get("effect", ".").replace("_", " ")
        return "."

    def _get_gene(self, hit: Dict) -> str:
        # 1. Try SnpEff (most reliable for VEP-like data)
        if "snpeff" in hit:
            snpeff = hit["snpeff"]
            if isinstance(snpeff, dict) and "ann" in snpeff:
                anns = snpeff["ann"]
                if isinstance(anns, list) and anns:
                    return anns[0].get("gene_name", ".")
                elif isinstance(anns, dict):
                    return anns.get("gene_name", ".")
                    
        # 2. Try RefSeq
        if "refseq" in hit:
             refseq = hit["refseq"]
             # refseq can be list or dict
             if isinstance(refseq, dict) and "gene" in refseq:
                 return refseq.get("gene", ".")
             elif isinstance(refseq, list) and len(refseq) > 0:
                 return refseq[0].get("gene", ".")

        # 3. Try CADD
        if "cadd" in hit:
            cadd = hit["cadd"]
            if isinstance(cadd, list): cadd = cadd[0]
            gene = cadd.get("genename")
            if gene: return gene

        return "."

    def _get_clinvar(self, hit: Dict) -> str:
        if "clinvar" in hit:
            cv = hit["clinvar"]
            # ClinVar structure varies (rcv, variant_id, etc)
            if isinstance(cv, dict):
                if "rcv" in cv:
                    rcv = cv["rcv"]
                    if isinstance(rcv, list):
                        return rcv[0].get("clinical_significance", ".")
                    elif isinstance(rcv, dict):
                        return rcv.get("clinical_significance", ".")
                # Fallback to simple sig
                if "sig" in cv:
                     return cv["sig"]
        return "."

    def _get_gnomad(self, hit: Dict) -> str:
        if "gnomad_genome" in hit:
            af = hit["gnomad_genome"].get("af", {}).get("af")
            if af is not None:
                return f"{af:.5f}"
        return "."
        
    def _get_rsid(self, hit: Dict) -> str:
        if "dbsnp" in hit:
            return hit["dbsnp"].get("rsid", ".")
        return "."

    def _get_tss(self, hit: Dict, var_pos: int) -> str:
        # 1. Try CADD dist_to_tss first (pre-computed)
        if "cadd" in hit:
            cadd = hit["cadd"]
            if isinstance(cadd, list): cadd = cadd[0]
            dist = cadd.get("dist_to_tss")
            if dist: return str(dist)
            
        # 2. Dynamic Calculation from RefSeq
        if var_pos == 0: return "."

        min_dist = float('inf')
        found = False
        
        if "refseq" in hit:
            refseq = hit["refseq"]
            # Ensure list
            if isinstance(refseq, dict): refseq = [refseq]
            
            if isinstance(refseq, list):
                for tx in refseq:
                    if not isinstance(tx, dict): continue
                    
                    # Look for genomic position
                    gpos = tx.get("genomic_pos")
                    if not gpos or not isinstance(gpos, dict):
                        continue
                        
                    start = gpos.get("start")
                    end = gpos.get("end")
                    strand = tx.get("strand", 1) # Default to + if unknown, or check format
                    
                    # MyVariant strand can be 1/-1 or "+/-"
                    is_reverse = str(strand) in ["-1", "-"]
                    
                    if start and end:
                        # TSS is start for (+), end for (-)
                        tss = end if is_reverse else start
                        
                        # Distance: Variant - TSS
                        # Convention: Negative = Upstream (Promoter), Positive = Downstream (Gene body/Intron)
                        # If (+): var - tss. If var < tss, negative.
                        # If (-): tss - var. If var > tss (upstream for neg), negative.
                        
                        if is_reverse:
                            dist = tss - var_pos
                        else:
                            dist = var_pos - tss
                            
                        if abs(dist) < abs(min_dist):
                            min_dist = dist
                            found = True

        if found:
            return str(min_dist)

        # 3. Fallback to SnpEff distance for upstream/downstream
        if "snpeff" in hit:
            snpeff = hit["snpeff"]
            if isinstance(snpeff, dict) and "ann" in snpeff:
                anns = snpeff["ann"]
                if isinstance(anns, list) and anns:
                    ann = anns[0]
                elif isinstance(anns, dict):
                    ann = anns
                else:
                    ann = {}
                
                effect = ann.get("effect", "")
                dist = ann.get("distance")
                
                if dist is not None:
                    if "upstream" in effect:
                        return f"-{dist}"
                    elif "downstream" in effect:
                        return f"+{dist}"
            
        return "."
        
    def _get_conservation(self, hit: Dict) -> str:
        if "dbnsfp" in hit:
            db = hit["dbnsfp"]
            if isinstance(db, list): db = db[0]
            
            phylop = None
            phast = None
            
            # New nested schema: dbnsfp.phylop.100way_vertebrate.score
            try:
                if "phylop" in db:
                    phylop = float(db["phylop"].get("100way_vertebrate", {}).get("score", 0))
                if "phastcons" in db:
                    phast = float(db["phastcons"].get("100way_vertebrate", {}).get("score", 0))
            except (ValueError, TypeError, AttributeError):
                pass
            
            # Fallback to old flat schema
            if phylop is None: phylop = db.get("phylop100way_vertebrate")
            if phast is None: phast = db.get("phastcons100way_vertebrate")
            
            scores = []
            if phylop is not None and phylop != "N/A": scores.append(f"PhyloP:{float(phylop):.2f}")
            if phast is not None and phast != "N/A": scores.append(f"PhastCons:{float(phast):.2f}")
            
            return " | ".join(scores) if scores else "."
        return "."

    def _get_eqtl(self, hit: Dict) -> str:
        if "gtex" in hit:
            gtex = hit["gtex"]
            if isinstance(gtex, list):
                 return f"eQTL: {len(gtex)} tissues"
            elif isinstance(gtex, dict):
                 tissues = list(gtex.keys())
                 if tissues:
                     return f"eQTL: {len(tissues)} tissues"
            
            return "eQTL: Present"
        return "."
