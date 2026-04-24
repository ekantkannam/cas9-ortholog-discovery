import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from Bio import Entrez, SeqIO
from Bio.Align import PairwiseAligner

Entrez.email = "ekantkannam@gmail.com"
QUERY = "Cas9 protein bacterial"
MAX_RECORDS = 100
MIN_LEN = 800
MAX_LEN = 1100

def run_pipeline():
    try:
        handle = Entrez.esearch(db="protein", term=QUERY, retmax=MAX_RECORDS)
        record = Entrez.read(handle)
        ids = record["IdList"]
        
        if not ids:
            print("No sequences found.")
            return

        handle = Entrez.efetch(db="protein", id=ids, rettype="fasta", retmode="text")
        sequences = list(SeqIO.parse(handle, "fasta"))
        
        filtered = [s for s in sequences if MIN_LEN <= len(s.seq) <= MAX_LEN]
        if len(filtered) < 2:
            filtered = sorted(sequences, key=lambda x: len(x.seq))[:20]

        df = pd.DataFrame([{
            "ID": s.id,
            "Description": s.description,
            "Length": len(s.seq),
            "Sequence": str(s.seq)
        } for s in filtered])
        
        # Saves directly to the results folder we created
        df.to_csv("results/cas9_orthologs_results.csv", index=False)

        aligner = PairwiseAligner()
        aligner.mode = 'global'
        n = len(filtered)
        matrix = np.zeros((n, n))

        for i in range(n):
            for j in range(n):
                if i == j:
                    matrix[i, j] = 100.0
                elif i < j:
                    score = aligner.score(filtered[i].seq, filtered[j].seq)
                    identity = max(0, (score / max(len(filtered[i].seq), len(filtered[j].seq))) * 100)
                    matrix[i, j] = identity
                    matrix[j, i] = identity

        plt.figure(figsize=(12, 10))
        labels = [s.id.split('.')[0] for s in filtered]
        
        sns.heatmap(
            matrix, 
            annot=True, 
            fmt=".1f", 
            cmap="mako", 
            xticklabels=labels, 
            yticklabels=labels,
            cbar_kws={'label': 'Sequence Identity %'}
        )
        
        plt.title(f"Sequence Identity Heatmap: Compact Cas9 Orthologs\n({MIN_LEN}-{MAX_LEN} aa)", fontsize=14)
        plt.xlabel("NCBI Accession ID")
        plt.ylabel("NCBI Accession ID")
        plt.tight_layout()
        
        # Saves directly to the results folder we created
        plt.savefig("results/cas9_identity_heatmap.png", dpi=300)
        print("Pipeline execution completed successfully.")

    except Exception as e:
        print(f"Execution error: {e}")

if __name__ == "__main__":
    run_pipeline()