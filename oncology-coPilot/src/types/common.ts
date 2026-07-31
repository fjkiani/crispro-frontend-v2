/**
 * RES-E2E-F2: shared genomic-analysis types.
 * Consumed by gauntlet-narrative/Stage3_ForgeSuperiorWeapon.tsx (GeneData).
 */

export interface GeneInfo {
  symbol: string;
  name?: string;
  ensembl_id?: string;
  uniprot_id?: string;
  chromosome?: string;
  function?: string;
}

export interface VariantInfo {
  hgvs_p?: string;
  hgvs_c?: string;
  classification?: string;
  zygosity?: string;
  vaf?: number;
}

export interface GeneData {
  gene_info: GeneInfo;
  variant?: VariantInfo;
  vulnerable_subdomain?: string;
  [key: string]: unknown;
}
