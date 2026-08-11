from pydantic import BaseModel


class PipelineConfig(BaseModel):
    seed: int = 42
    mibig_version: str | None = None
    pdb_release_date: str | None = None
    ncbi_taxdump_date: str | None = None
    pfam_version: str | None = None
    antismash_version: str | None = None
    metaspades_version: str | None = None
    checkm2_version: str | None = None
    busco_version: str | None = None

    def validate_reproducibility(self) -> bool:
        return all((self.seed, self.mibig_version, self.pdb_release_date, self.ncbi_taxdump_date, self.pfam_version, self.antismash_version, self.metaspades_version, self.checkm2_version, self.busco_version))
