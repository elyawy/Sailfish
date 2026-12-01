We provide additional usage examples here. The following examples demonstrate more advanced simulation scenarios using the `msasim` package: partitioned simulations, mixture models, and clade-specific models.

## Partition models

Use `Partitions` to simulate several independent genes/regions (each with its own tree, indel model, and substitution model) and merge them into a single concatenated alignment. Taxa missing from a given partition are gap-filled, so partitions don't need to share the same taxon set.

```python
from msasim import SimProtocol, ReplacementModelSpec, MODEL_CODES, ALPHABET_CODES
from msasim.advanced import Partitions, PartitionModel

# gene 1: fast-evolving, present in 3 taxa
gene1 = PartitionModel(
    name="gene1",
    replacement_model=ReplacementModelSpec(model=MODEL_CODES.GTR, alphabet=ALPHABET_CODES.DNA,
                                            model_parameters=[0.25, 0.25, 0.25, 0.25, 1.0, 4.0, 1.0, 1.0, 4.0, 1.0]),
    indel_model=SimProtocol("(A:0.4,(B:0.3,C:0.3):0.1);", root_seq_size=300, seed=1),
)

# gene 2: slower, present in a different (partially overlapping) taxon set
gene2 = PartitionModel(
    name="gene2",
    replacement_model=ReplacementModelSpec(model=MODEL_CODES.NUCJC, alphabet=ALPHABET_CODES.DNA),
    indel_model=SimProtocol("(A:0.1,D:0.1);", root_seq_size=450, seed=2),
)

partitions = Partitions()
partitions.add_partition(gene1)
partitions.add_partition(gene2)
partitions.simulate(output_path="concatenated.fasta")
# → taxa A, B, C, D are all written; B/C are gapped across gene2's columns, D is gapped across gene1's columns
```

## Mixture models

Use `MixtureModel` + `Mixture` to simulate a single alignment where each site is drawn from one of several substitution models at random, according to given weights. All models must share the same alphabet. This is useful for approximating rate/model heterogeneity that isn't captured by a single model (e.g. a mix of conserved and fast-evolving site classes).

```python
from msasim import SimProtocol, ReplacementModelSpec, MODEL_CODES, ALPHABET_CODES
from msasim.advanced import MixtureModel, Mixture

conserved = ReplacementModelSpec(model=MODEL_CODES.WAG, alphabet=ALPHABET_CODES.PROTEIN)
fast = ReplacementModelSpec(model=MODEL_CODES.JONES, alphabet=ALPHABET_CODES.PROTEIN)

protocol = SimProtocol("(A:0.2,(B:0.1,C:0.3):0.05);", root_seq_size=500, seed=7)

mixture_model = MixtureModel(
    name="conserved_fast_mix",
    replacement_models=[conserved, fast],
    model_weights=[0.8, 0.2],  # 80% of sites conserved, 20% fast-evolving
    indel_model=protocol,
)

msa = Mixture(mixture_model).simulate()
msa.write_msa("mixture_output.fasta")
```

Note: the alignment's length and gap structure come entirely from the indel model in `MixtureModel.indel_model` — only the substitutions at each site are drawn per-model.

## Clade-specific models

Use `CladeModel` + `CladeSimulator` to let some clades evolve under their own substitution and indel model, in a single alignment. A clade is the whole subtree below the most recent common ancestor (MRCA) of the listed taxa.

```python
from msasim import SimProtocol, ReplacementModelSpec, MODEL_CODES, ALPHABET_CODES
from msasim.advanced import CladeModel, CladeSimulator

# tree, root length, seed, and the indel settings used outside the clades
protocol = SimProtocol("((A:0.3,B:0.3):0.2,(C:0.3,D:0.3):0.2);", root_seq_size=300,
                       insertion_rate=0.01, deletion_rate=0.01, seed=1)
base_model = ReplacementModelSpec(model=MODEL_CODES.WAG, alphabet=ALPHABET_CODES.PROTEIN)

# clade (A,B): its own substitution model and a higher insertion rate
clade_ab = CladeModel(
    taxa=["A", "B"],
    replacement_model=ReplacementModelSpec(model=MODEL_CODES.JONES, alphabet=ALPHABET_CODES.PROTEIN),
    insertion_rate=0.05,  # unset indel settings are inherited
)

msa = CladeSimulator(protocol, base_model, [clade_ab]).simulate()
msa.write_msa("clade_specific.fasta")  # includes all nodes, also ancestral sequences
```

Notes:
- The branch leading to the clade's MRCA uses the outer model; the clade model applies below it.
- Optional indel settings per clade: `insertion_rate`, `deletion_rate`, `insertion_dist`, `deletion_dist`.
- Several clades can be given, and they may be nested; the inner clade wins.
- All clades must use the same `site_rate_model` as the base model, since site rates are shared across the tree.
- Codon models are not supported.