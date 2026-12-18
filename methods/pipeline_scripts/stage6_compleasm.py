"""Run either mode of local Compleasm 0.2.10 with no online version lookup."""
from pathlib import Path
import sys
import compleasm

db = Path("/srv/zavitan/db/mb_downloads")

class LocalLibrary:
    def __init__(self, odb, download_dir):
        self.download_dir = str(db)
        self.lineage_description = {}
        for line in (db / "file_versions.tsv").read_text().splitlines():
            fields = line.split()
            if fields and fields[0] == "poales_odb12":
                self.lineage_description[fields[0]] = fields[1:4] + [str(db / fields[0])]
                break

    def download_lineage(self, lineage, odb):
        folder = db / "poales_odb12"
        if odb != "odb12" or lineage.split("_")[0] != "poales":
            raise ValueError((lineage, odb))
        for name in ("scores_cutoff", "refseq_db.faa.gz"):
            if not (folder / name).is_file():
                raise FileNotFoundError(folder / name)
        if not any((folder / "hmms").glob("*.hmm")):
            raise FileNotFoundError(folder / "hmms")

compleasm.Downloader = LocalLibrary
if len(sys.argv) > 1:
    sys.argv.extend(["-L", str(db), "--odb", "odb12"])
    compleasm.main()
else:
    compleasm.ProteinRunner("TdZav_T2T_v2.HC.pep.fa", "compleasm_proteins",
                            str(db), "poales", "odb12", 24, "hmmsearch").run()
