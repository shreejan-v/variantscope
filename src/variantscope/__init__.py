"""VariantScope - quality control and interpretation of genetic variants.

VariantScope reads a VCF file, computes the quality-control metrics that
matter when deciding whether a variant call set is trustworthy, and explains
what those metrics mean rather than only printing them.
"""

__version__ = "0.1.0"
__author__ = "Shreejan V"

from variantscope.vcf import Variant, VcfHeader, read_vcf

__all__ = ["Variant", "VcfHeader", "read_vcf", "__version__"]
