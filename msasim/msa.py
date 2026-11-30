"""Multiple sequence alignment output"""

import _Sailfish
import sys

from typing import Dict, List

class Msa:
    """MSA result from simulation"""
    
    def __init__(self, events: List[_Sailfish.IndelEvent], simContext: _Sailfish.SimulationContext):
        self._simContext = simContext
        self._msa = _Sailfish.Msa(events, simContext)

    def generate_msas(self, node):
        self._msa.generate_msas(node)
    
    def get_length(self) -> int:
        return self._msa.length()
    
    def get_simulation_length(self) -> int:
        """Width of the full simulation, including columns that are gaps in all written rows."""
        return self._msa.simulation_length()
    
    def get_root_positions_in_msa(self) -> List[int]:
        """Column of each root site in the written alignment.
        Sites that appear in no written row get the maximal size_t value."""
        column_of = {sim: out for out, sim in enumerate(self._msa.get_output_columns())}
        missing = 2 * sys.maxsize + 1
        return [column_of.get(position, missing) for position in self._msa.get_root_positions_in_msa()]
    
    def get_num_sequences(self) -> int:
        return self._msa.num_sequences()
    
    def fill_substitutions(self, sequenceContainer) -> None:
        self._msa.fill_substitutions(sequenceContainer)
    
    def print_msa(self) -> str:
        return self._msa.print_msa()
    
    def get_msa_row(self, row_num: int) -> str:
        return self._msa.get_msa_row_string(row_num).rstrip()
    
    def write_msa(self, file_path) -> None:
        self._msa.write_msa(file_path)

    def get_per_site_rate_categories(self) -> List[int]:
        """Rate category of each column in the written alignment (None if not set during indel simulation)."""
        categories = self._msa.get_per_site_rate_categories()
        if categories is None:
            return None
        return [categories[column] for column in self._msa.get_output_columns()]
    
    def get_sparse_msa(self) -> Dict[str, str]:
        return self._msa.get_sparse_msa()
    
    def set_char_len(self, char_len: int) -> None:
        self._msa.set_char_len(char_len)