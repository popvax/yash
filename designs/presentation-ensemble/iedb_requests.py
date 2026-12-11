"""Write the six peptide-only IEDB request bodies locally. Does not submit jobs."""
import json
import sys
from pathlib import Path


def build(folder):
    alleles = (folder / "alleles.txt").read_text().strip().split(",")
    batches = [(folder / f"net-{i}.txt").read_text().splitlines() for i in range(6)]
    if (len(set(alleles)) != 6 or len(alleles) != 6 or
            [len(batch) for batch in batches] != [500]*5 + [414] or
            len(set().union(*batches)) != 2914):
        raise ValueError("Expected the Design 4 target batches and six alleles")
    for i, peptides in enumerate(batches):
        stage = dict(stage_number=1, stage_type="prediction", tool_group="mhci",
                     input_sequence_text="\n".join(peptides),
                     input_parameters=dict(alleles=",".join(alleles), peptide_length_range=None,
                                           predictors=[dict(type="binding", method="netmhcpan_el-4.2")]))
        payload = dict(pipeline_id="", run_stage_range=[1, 1], stages=[stage])
        with (folder / f"request-{i}.json").open("x") as output:
            json.dump(payload, output, indent=2)
            output.write("\n")


if __name__ == "__main__":
    build(Path(sys.argv[1]))
