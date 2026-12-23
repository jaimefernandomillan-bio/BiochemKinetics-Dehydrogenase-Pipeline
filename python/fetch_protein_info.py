import json
from pathlib import Path
from Bio import SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis

BASE_DIR = Path(__file__).resolve().parent.parent
FASTA_PATH = BASE_DIR / "data" / "raw_sequence.fasta"
OUTPUT_PATH = BASE_DIR / "output" / "protein_summary.json"


def analyze_protein(fasta_path: Path) -> dict:
    if not fasta_path.exists():
        raise FileNotFoundError(f"No se encontró el archivo FASTA en: {fasta_path}")

    record = next(SeqIO.parse(str(fasta_path), "fasta"))
    seq_str = str(record.seq).replace("*", "").strip().upper()

    analysis = ProteinAnalysis(seq_str)
    ext_reduced, ext_oxidized = analysis.molar_extinction_coefficient()

    summary = {
        "id": record.id,
        "descripcion": record.description,
        "longitud_aa": len(seq_str),
        "peso_molecular_Da": round(analysis.molecular_weight(), 2),
        "punto_isoelectrico_pI": round(analysis.isoelectric_point(), 3),
        "coeficiente_extincion_M1_cm1": {
            "cisteinas_reducidas": ext_reduced,
            "puentes_disulfuro_oxidados": ext_oxidized,
        },
        "composicion_aa_porcentaje": {
            aa: round(pct * 100, 2)
            for aa, pct in sorted(analysis.amino_acids_percent.items())
        },
    }
    return summary


if __name__ == "__main__":
    OUTPUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    result = analyze_protein(FASTA_PATH)

    with open(OUTPUT_PATH, "w", encoding="utf-8") as f:
        json.dump(result, f, indent=4, ensure_ascii=False)

    print(f"Resumen fisicoquímico guardado en: {OUTPUT_PATH}")
    print(f"Enzima: {result['id']} | MW: {result['peso_molecular_Da']} Da | pI: {result['punto_isoelectrico_pI']}")
