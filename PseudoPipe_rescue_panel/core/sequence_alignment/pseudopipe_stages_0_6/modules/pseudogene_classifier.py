#!/usr/bin/env python
"""
Pseudogene Classifier Module - Adapted from PseudoPipe's makeGenes2.py getClass()

Classifies pseudogene candidates into types:
- FP (False Positive): Low identity or high E-value
- PSSD (Processed Pseudogene): Single exon, good coverage (>70%)
- FRAG (Fragment): Single exon, poor coverage (<70%)
- DUP (Duplicated): Multi-exon
- GENE-SINGLE: Single exon, near-perfect match (likely real gene)
- GENE-MULT: Multi-exon, near-perfect match (likely real gene)
- OR (Olfactory Receptor): Special case
- Numt (Mitochondrial): Special case

Thresholds (from PseudoPipe):
- E-value cutoff: 1e-10
- Identity cutoff: 40%
- Coverage cutoff for processed: 70%
- "Real gene" threshold: >95% identity AND >95% coverage
"""


class PseudogeneClassifier:
    """Classify pseudogene candidates into types"""
    
    def __init__(self, exp_cutoff=1e-10, ident_cutoff=0.40, cov_cutoff=0.70):
        """
        Initialize classifier
        
        Args:
            exp_cutoff: E-value threshold (default: 1e-10)
            ident_cutoff: Identity threshold as fraction (default: 0.40 = 40%)
            cov_cutoff: Coverage threshold for processed (default: 0.70 = 70%)
        """
        self.exp_cutoff = exp_cutoff
        self.ident_cutoff = ident_cutoff
        self.cov_cutoff = cov_cutoff
    
    def classify(self, num_exons, frac, expect, ident, disable='0', polya='0',
                 query=None, special_hash=None):
        """
        Classify a pseudogene candidate
        
        Args:
            num_exons: Number of exons (1 = processed, >1 = duplicated)
            frac: Coverage fraction (query_aligned / query_length)
            expect: E-value
            ident: Identity fraction (0.0 to 1.0)
            disable: Disablement status ('0' = no disabling mutations, 'd'/'D' = has mutations)
            polya: Poly-A tail status ('0' = no, '1' = yes)
            query: Query protein ID (for special classifications)
            special_hash: Dict mapping query IDs to (comment, comment2) tuples
                         Used for OR, Numt, RP classifications
        
        Returns:
            tuple: (original_class, refined_class)
                   e.g., ('PSSD0', 'PSSD1') or ('FRAG', 'FRAG')
        """
        # Default: no special classification
        if special_hash is None:
            special_hash = {}
        
        # Step 1: False Positive filter
        if expect > self.exp_cutoff or ident < self.ident_cutoff:
            return ('FP', 'FP')
        
        # Step 2: Classify based on exon count
        if num_exons == 1:
            # Single exon: PSSD, FRAG, or GENE-SINGLE
            if frac > 0.95 and disable == '0' and ident > 0.95:
                kind = 'GENE-SINGLE'
            elif frac >= self.cov_cutoff:
                kind = f'PSSD{disable}{polya}'
            else:
                kind = 'FRAG'
        else:
            # Multi-exon: DUP or GENE-MULT
            if (frac > 0.95 and disable == '0' and ident > 0.95):
                kind = 'GENE-MULT'
            else:
                kind = 'DUP'
        
        # Step 3: Refine classification based on special hash
        kind_new = kind
        
        # Get special annotations (if any)
        if query and query in special_hash:
            comment, comment2 = special_hash[query]
        else:
            comment, comment2 = ('', '')
        
        # Apply refinement rules (from PseudoPipe)
        if kind.startswith('PSSD') and disable == '0':
            kind_new = 'PSSD2'
        
        if kind.startswith('PSSD') and ('d' in disable or 'D' in disable):
            kind_new = 'PSSD1'
        
        if ('PSSD' in kind or 'GENE-SINGLE' in kind) and comment == 'RP':
            kind_new = 'PSSD1'
        
        if kind.startswith('PSSD') and comment == 'OR':
            kind_new = 'OR'
        
        if kind.startswith('PSSD') and 'Numt' in comment:
            kind_new = 'Numt'
        
        return (kind, kind_new)
    
    def is_borderline(self, expect, ident, frac):
        """
        Check if a candidate is "borderline" (below standard thresholds but still interesting)
        
        Borderline criteria:
        - Good E-value (<=1e-10) AND
        - Either identity <40% OR coverage <70% (but not both too low)
        
        Args:
            expect: E-value
            ident: Identity fraction
            frac: Coverage fraction
            
        Returns:
            bool: True if borderline
        """
        # Must have good E-value
        if expect > self.exp_cutoff:
            return False
        
        # Must fail at least one threshold (but not be terrible)
        # Borderline = good alignment but slightly below cutoffs
        is_borderline_ident = (ident >= 0.30 and ident < self.ident_cutoff)
        is_borderline_cov = (frac >= 0.50 and frac < self.cov_cutoff)
        
        return is_borderline_ident or is_borderline_cov
    
    def classify_with_borderline(self, num_exons, frac, expect, ident,
                                  disable='0', polya='0', query=None, special_hash=None):
        """
        Classify a pseudogene and indicate if it's borderline
        
        Returns:
            dict: {
                'original_class': str,
                'refined_class': str,
                'is_borderline': bool,
                'passes_standard': bool  # True if passes standard PseudoPipe filters
            }
        """
        # Standard classification
        original_class, refined_class = self.classify(
            num_exons, frac, expect, ident, disable, polya, query, special_hash
        )
        
        # Check borderline status
        is_borderline = self.is_borderline(expect, ident, frac)
        
        # Check if passes standard filters
        passes_standard = (expect <= self.exp_cutoff and ident >= self.ident_cutoff)
        
        return {
            'original_class': original_class,
            'refined_class': refined_class,
            'is_borderline': is_borderline,
            'passes_standard': passes_standard
        }


def main():
    """Example usage"""
    classifier = PseudogeneClassifier()
    
    # Example 1: Standard processed pseudogene
    result1 = classifier.classify(num_exons=1, frac=0.85, expect=1e-50, ident=0.65)
    print(f"Example 1 (PSSD): {result1}")
    
    # Example 2: Borderline case (low coverage)
    result2 = classifier.classify_with_borderline(num_exons=1, frac=0.65, expect=1e-15, ident=0.55)
    print(f"Example 2 (Borderline): {result2}")
    
    # Example 3: False positive
    result3 = classifier.classify(num_exons=1, frac=0.80, expect=1e-5, ident=0.35)
    print(f"Example 3 (FP): {result3}")
    
    # Example 4: Real gene
    result4 = classifier.classify(num_exons=1, frac=0.98, expect=0.0, ident=0.99)
    print(f"Example 4 (GENE): {result4}")
    
    # Example 5: Fragment
    result5 = classifier.classify(num_exons=1, frac=0.45, expect=1e-30, ident=0.75)
    print(f"Example 5 (FRAG): {result5}")
    
    # Example 6: Duplicated
    result6 = classifier.classify(num_exons=3, frac=0.85, expect=1e-40, ident=0.70)
    print(f"Example 6 (DUP): {result6}")


if __name__ == '__main__':
    main()

