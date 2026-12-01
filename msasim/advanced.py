"""Advanced simulation models"""

from dataclasses import dataclass

import pathlib
import numpy as np
from typing import List, Optional
import warnings

import _Sailfish
from .protocol import SimProtocol
from .msa import Msa
from .substitutions import ReplacementModelSpec, SubstitutionModel
from .simulator import Simulator
from .constants import ALPHABET_CODES
from .distributions import Distribution
from .tree import Tree

@dataclass
class PartitionModel:
    """Partition model for advanced simulations.

    Attributes:
        name (str): Name of the partition model.
        replacement_model (ReplacementModelSpec): Substitution model used in the partition.
        indel_model (SimProtocol): Indel model used in the partition.
        """
    name: str
    replacement_model: ReplacementModelSpec
    indel_model: SimProtocol



class Partitions:
    def __init__(self):
        self._partitions: List[PartitionModel] = []
        

    def add_partition(self, partition: PartitionModel):
        self._partitions.append(partition)

    def merge_msas_to_file(self, msas: List[Msa], output_path: pathlib.Path) -> None:
        partition_dicts = []
        for msa in msas:
            rows = {}
            for i in range(msa.get_num_sequences()):
                name, seq = msa.get_msa_row(i).split("\n", 1)
                rows[name.lstrip(">")] = seq
            partition_dicts.append((rows, msa.get_length()))

        all_taxa = set()
        for rows, _ in partition_dicts:
            all_taxa.update(rows.keys())

        with open(output_path, "w") as f:
            for taxon in sorted(all_taxa):
                sequence = "".join(
                    rows.get(taxon, "-" * length) for rows, length in partition_dicts
                )
                f.write(f">{taxon}\n{sequence}\n")
                
        
            
    
    def simulate(self, output_path: pathlib.Path) -> None:
        if not self._partitions:
            raise ValueError("no partitions added, use add_partition() first")
        msa_results = []
        for partition in self._partitions:
            # Simulation logic for each partition
            simulator = Simulator(simProtocol=partition.indel_model,
                                  replacement_model=partition.replacement_model)
            
            msa = simulator()
            msa_results.append(msa)

        self.merge_msas_to_file(msa_results, output_path)


@dataclass
class MixtureModel:
    """Mixture model for advanced simulations.

    Attributes:
        name (str): Name of the mixture model.
        replacement_models (List[ReplacementModelSpec]): Substitution models used in the mixture.
        model_weights (List[float]): Weights for each substitution model, must sum to 1.0.
        indel_model (SimProtocol): Indel model used in the mixture.
        """
    name: str
    replacement_models: List[ReplacementModelSpec]
    model_weights: List[float] # must sum to 1.0
    indel_model: SimProtocol

    def __post_init__(self):
        # all models must be of the same type (nucleotide or amino acid)
        model_types = {model.alphabet for model in self.replacement_models}
        if len(model_types) > 1:
            raise ValueError("All replacement models must be of the same type (nucleotide or amino acid)")
        if len(self.replacement_models) != len(self.model_weights):
            raise ValueError("replacement_models and model_weights must have the same length")
        if not (0.999 <= sum(self.model_weights) <= 1.001):  # Allowing for floating point error
            raise ValueError("model_weights must sum to 1.0")

class Mixture:
    """
    Mixture simulation model for advanced simulations.
    How this works: We intialize separately a single indle only simulator, 
    and a substitution only simulator for each of the models in the mixture.
    the indel only sim creates the template msa and decides the length of the overall msa.
    the substitution only sims are then sampled at random for each site - each one then simulates a single site
    the sites are combined and the MSA is filled with them.
    finally we return the MSA to the user.
    """
    def __init__(self, mixture_model: MixtureModel):
        self.mixture_model = mixture_model
        self.indel_model = mixture_model.indel_model
        self._rng = np.random.default_rng(self.indel_model.get_seed())  # Seed the random number generator for reproducibility
        # initialize simulators for each replacement model
        self.substitution_simulators = []
        for model in self.mixture_model.replacement_models:
            sub_model = SubstitutionModel(model)
            self.substitution_simulators.append(sub_model)

    def simulate(self) -> Msa:
        # Simulation logic for the mixture model
        # Step 1: Simulate the indel model to get the template MSA
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            indel_simulator = Simulator(simProtocol=self.indel_model)
            
        sim_context = indel_simulator.protocol.get_sim_context()
        template_msa = indel_simulator()
        sparse_msa: List[List[int]] = template_msa.get_sparse_msa()
        

        msa_length  = template_msa.get_length()

        lengths_per_model =self._rng.multinomial(msa_length, self.mixture_model.model_weights)
        model_ids = np.repeat(np.arange(len(self.mixture_model.replacement_models)), lengths_per_model)
        perm = self._rng.permutation(msa_length)
        model_ids = model_ids[perm]

        substitution_only_msas = []
        
        for model_idx, length in enumerate(lengths_per_model):
            # Step 2: Sample a replacement model based on the weights
            current_model: SubstitutionModel = self.substitution_simulators[model_idx]
            # Step 3: Simulate a single site using the sampled replacement model
            sub_simulator = current_model.build_substitution_simulator(sim_context)
            temp_msa = Msa(length, sim_context)

            sequences = sub_simulator.simulate_substitutions(length, "" ,temp_msa._msa.get_root_positions_in_msa())

            substitution_only_msas.append(sequences)
        
        # concat the simulated sequences from each model to form the final MSA
        # after a row concat shuffle with the model_ids to ensure the sites are in the correct order
        # underlying object in sequences is SparseSequenceContainer which is a vector of SparseSequence objects,
        # each of which is a std::string on the C++ side.
        # sparse_msa is a std::vector<std::vector<int>> encoding.
        # 


        num_sequences = template_msa.get_num_sequences()
        sparse_rows = []

        for row in range(num_sequences):
            # Step 6: concat this row's chars across models, grouped order
            grouped_seq = "".join(substitution_only_msas[m][row] for m in range(len(lengths_per_model)))

            # Step 7: reorder into final site order using perm
            grouped_arr = np.array(list(grouped_seq))
            final_arr = grouped_arr[perm]

            # Step 8: strip gaps using this row's run-length blocks
            sparse_chars = []
            pos = 0
            for block in sparse_msa[row]:
                if block < 0:
                    pos += -block  # gap block, skip in dense array
                else:
                    sparse_chars.append("".join(final_arr[pos:pos + block]))
                    pos += block
            sparse_rows.append("".join(sparse_chars))

        # Step 9
        template_msa.fill_substitutions(_Sailfish.SparseSequenceContainer(sparse_rows))

        return template_msa


_EPS = 1e-6  # length of branches outside a clade in the substitution-only runs


@dataclass
class CladeModel:
    """A clade defined by its taxa, simulated under its own substitution and indel model.

    Attributes:
        taxa: leaf names. The clade is the subtree rooted at the MRCA of these taxa.
        replacement_model: substitution model used on the branches inside the clade.
        insertion_rate, deletion_rate, insertion_dist, deletion_dist: indel settings used on the
            branches inside the clade. If None, inherited from the surrounding clade or indel_model.
    """
    taxa: List[str]
    replacement_model: ReplacementModelSpec
    insertion_rate: Optional[float] = None
    deletion_rate: Optional[float] = None
    insertion_dist: Optional[Distribution] = None
    deletion_dist: Optional[Distribution] = None


class _Node:
    def __init__(self, name: str, length: float):
        self.name = name
        self.length = length
        self.children: List["_Node"] = []
        self.leaves: frozenset = frozenset()


def _read_tree(node) -> _Node:
    out = _Node(node.name, node.distance_to_father())
    kids = [_read_tree(s) for s in node.sons]
    out.children = kids
    out.leaves = frozenset([out.name]) if not kids else frozenset().union(*(k.leaves for k in kids))
    return out


def _preorder(node: _Node) -> List[_Node]:
    out = [node]
    for c in node.children:
        out += _preorder(c)
    return out


def _find_mrca(root: _Node, taxa: frozenset) -> _Node:
    node = root
    while True:
        nxt = [c for c in node.children if taxa <= c.leaves]
        if not nxt:
            return node
        node = nxt[0]


def _newick(node: _Node, inside: frozenset, is_root: bool = True) -> str:
    length = node.length if node.name in inside else _EPS
    tail = ";" if is_root else f":{length}"
    if not node.children:
        return f"{node.name}{tail}"
    return "(" + ",".join(_newick(c, inside, False) for c in node.children) + ")" + tail


class CladeSimulator:
    """Simulate one MSA where some clades evolve under their own substitution and indel model.

    How it works
    ------------
    1. Simulate the whole tree once (per-branch indel settings + base model), saving all nodes.
    2. For each clade (outer clades first):
       - build a tree with the same topology where every branch outside the clade is ~0 long,
       - run a substitution-only simulation on it under the clade model, using the gap structure
         of the step-1 MSA and the clade MRCA's residues as the root,
       - overwrite the sequences of the nodes inside the clade.
    Inserted residues start evolving on the branch where they appear, so the result is exact
    (also for non-stationary clade models).

    Args:
        indel_model: SimProtocol with the tree, root length, seed and the indel settings used
            outside the clades.
        base_model: substitution model for the part of the tree outside the clades.
        clades: clades with their own model; each clade is the whole subtree below the MRCA of its
            taxa (so the taxa may name only some of its leaves). Clades may be nested.
    """

    def __init__(self, indel_model: SimProtocol, base_model: ReplacementModelSpec,
                 clades: List[CladeModel]):
        self.indel_model = indel_model
        self.base_model = base_model
        self.clades = clades
        self._root = _read_tree(indel_model.get_tree()._get_Sailfish_tree().root)
        self._nodes = {n.name: n for n in _preorder(self._root)}
        self._validate()
        self._protocol = self._build_protocol()
        self._contexts = self._build_clade_contexts()

    # ------------------------------------------------------------------
    def _validate(self) -> None:
        if self.base_model.alphabet == ALPHABET_CODES.CODON:
            raise NotImplementedError("clade-specific models do not support codon models yet")
        leaves = self._root.leaves
        self._mrcas = []
        for clade in self.clades:
            taxa = frozenset(clade.taxa)
            unknown = taxa - leaves
            if unknown:
                raise ValueError(f"unknown taxa: {sorted(unknown)}")
            if len(taxa) < 2:
                raise ValueError("a clade needs at least 2 taxa")
            if clade.replacement_model.alphabet != self.base_model.alphabet:
                raise ValueError("clade model alphabet must match the base model alphabet")
            if vars(clade.replacement_model.site_rate_model) != vars(self.base_model.site_rate_model):
                raise ValueError("clade models must use the same site_rate_model as the base model "
                                 "(site rates are shared across the whole tree)")
            mrca = _find_mrca(self._root, taxa)
            if mrca is self._root:
                raise ValueError("the clade cannot be the whole tree; use the base model instead")
            self._mrcas.append(mrca)
        # subtrees of a tree are always nested or disjoint, so only identical clades can clash
        for i, a in enumerate(self._mrcas):
            for b in self._mrcas[i + 1:]:
                if a is b:
                    raise ValueError("two clades have the same MRCA")

    # ------------------------------------------------------------------
    def _outer_first(self) -> List[int]:
        return sorted(range(len(self.clades)), key=lambda k: -len(self._mrcas[k].leaves))

    def _build_protocol(self) -> SimProtocol:
        """Copy of indel_model with the clade indel settings on the clade branches."""
        base = self.indel_model
        settings = {
            "insertion_rate": list(base.insertion_rates),
            "deletion_rate": list(base.deletion_rates),
            "insertion_dist": list(base.insertion_dists),
            "deletion_dist": list(base.deletion_dists),
        }
        # Sailfish numbers nodes in pre-order; branch i leads to node i + 1
        branch_of = {n.name: i - 1 for i, n in enumerate(_preorder(self._root))}
        for k in self._outer_first():
            for node in _preorder(self._mrcas[k])[1:]:
                for field, values in settings.items():
                    value = getattr(self.clades[k], field)
                    if value is not None:
                        values[branch_of[node.name]] = value

        # zero rates here, so that the protocol only counts as having indels if the lists do
        protocol = SimProtocol(base.get_tree(), root_seq_size=base.get_sequence_size(),
                               insertion_rate=0.0, deletion_rate=0.0,
                               minimum_seq_size=base._min_seq_size, seed=base.get_seed())
        protocol.set_insertion_rates(insertion_rates=settings["insertion_rate"])
        protocol.set_deletion_rates(deletion_rates=settings["deletion_rate"])
        protocol.set_insertion_length_distributions(insertion_dists=settings["insertion_dist"])
        protocol.set_deletion_length_distributions(deletion_dists=settings["deletion_dist"])
        return protocol

    def _build_clade_contexts(self) -> List[_Sailfish.SimulationContext]:
        """One context per clade, kept between calls so that replicates are independent."""
        names = [n.name for n in _preorder(self._root)]
        self._clade_trees = []  # the contexts do not keep their trees alive
        contexts = []
        for k, mrca in enumerate(self._mrcas):
            inside = frozenset(n.name for n in _preorder(mrca)) - {mrca.name}
            tree_z = Tree(_newick(self._root, inside))
            check = [n.name for n in _preorder(_read_tree(tree_z._get_Sailfish_tree().root))]
            assert check == names, "node names/order differ between the full and the clade tree"
            # derived from (seed, clade), so it does not coincide with the main seed of another run
            seed = np.random.SeedSequence([self.indel_model.get_seed(), k + 1]).generate_state(1, np.uint64)
            context = _Sailfish.SimulationContext(tree_z._get_Sailfish_tree(), int(seed[0]))
            context.set_save_all()
            self._clade_trees.append(tree_z)
            contexts.append(context)
        return contexts

    # ------------------------------------------------------------------
    def simulate(self) -> Msa:
        # 1. whole tree: per-branch indels + base model, all nodes saved
        sim = Simulator(self._protocol, replacement_model=self.base_model)
        sim.save_all_nodes_sequences()
        msa = sim()
        names, template = [], {}
        for i in range(msa.get_num_sequences()):
            name, seq = msa.get_msa_row(i).split("\n", 1)
            names.append(name.lstrip(">"))
            template[names[-1]] = seq
        rows = dict(template)  # current gapped rows, updated clade by clade
        row_of = {name: i for i, name in enumerate(names)}
        n_columns = msa.get_simulation_length()
        rate_categories = sim._substitution_simulator.get_per_site_rate_categories()

        # 2. clades, outer first
        for k in self._outer_first():
            mrca, clade = self._mrcas[k], self.clades[k]
            inside = frozenset(n.name for n in _preorder(mrca)) - {mrca.name}
            context = self._contexts[k]
            model = SubstitutionModel(clade.replacement_model)
            ss = model.build_substitution_simulator(context)
            ss.set_aligned_sequence_map(msa._msa)
            ss.set_per_site_rate_categories(rate_categories)
            mrca_row = rows[mrca.name]
            positions = _Sailfish.IntVector([j for j, c in enumerate(mrca_row) if c != "-"])
            subs = list(ss.simulate_substitutions(n_columns, mrca_row.replace("-", ""), positions))

            for name in inside:  # keep the step-1 gap pattern, replace residues
                chars = iter(subs[row_of[name]])
                rows[name] = "".join("-" if g == "-" else next(chars) for g in template[name])

        # 3. write the result back into the Msa object
        container = _Sailfish.SparseSequenceContainer([rows[n].replace("-", "") for n in names])
        msa.fill_substitutions(container)
        return msa