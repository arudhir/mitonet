"""
PyPath integration for querying biological network databases.

This module provides functionality to query protein-protein interaction networks
from various biological databases using PyPath/OmniPath, and format them for
visualization and storage.
"""

import logging
from typing import Dict, List, Optional, Set, Tuple
from dataclasses import dataclass
import networkx as nx

# PyPath imports
try:
    from pypath.omnipath import interactions
    from pypath.omnipath import complexes
    from pypath.share import curl, settings
    PYPATH_AVAILABLE = True
except ImportError:
    PYPATH_AVAILABLE = False
    logging.warning("PyPath not available. Install with: pip install pypath-omnipath")

logger = logging.getLogger(__name__)


@dataclass
class InteractionData:
    """Represents a protein-protein interaction."""
    source: str
    target: str
    source_name: Optional[str] = None
    target_name: Optional[str] = None
    confidence: float = 0.5
    evidence_types: List[str] = None
    databases: List[str] = None
    pubmed_ids: List[str] = None

    def __post_init__(self):
        if self.evidence_types is None:
            self.evidence_types = []
        if self.databases is None:
            self.databases = []
        if self.pubmed_ids is None:
            self.pubmed_ids = []


class PyPathQuerier:
    """
    Query biological network databases using PyPath.

    Provides methods to retrieve protein-protein interactions by:
    - Pathway identifiers (Reactome, KEGG, etc.)
    - Gene/protein identifiers
    - Protein complexes
    """

    def __init__(self, organism: str = 'human'):
        """
        Initialize the PyPath querier.

        Args:
            organism: Organism name (default: 'human')
        """
        if not PYPATH_AVAILABLE:
            raise ImportError(
                "PyPath is not installed. Install with: pip install pypath-omnipath"
            )

        self.organism = organism
        self._interaction_cache = None
        logger.info(f"Initialized PyPathQuerier for organism: {organism}")

    def get_all_interactions(self, force_refresh: bool = False) -> List[InteractionData]:
        """
        Get all protein-protein interactions from OmniPath.

        Args:
            force_refresh: Force refresh the cache

        Returns:
            List of InteractionData objects
        """
        if self._interaction_cache is None or force_refresh:
            logger.info("Fetching all interactions from OmniPath...")

            # Query OmniPath for all interactions
            interaction_df = interactions.AllInteractions.get(
                genesymbols=True,
                organism=9606 if self.organism.lower() == 'human' else None
            )

            logger.info(f"Retrieved {len(interaction_df)} interactions from OmniPath")

            # Convert to InteractionData objects
            interactions_list = []
            for _, row in interaction_df.iterrows():
                interaction = InteractionData(
                    source=row.get('source_genesymbol', row.get('source', '')),
                    target=row.get('target_genesymbol', row.get('target', '')),
                    source_name=row.get('source_genesymbol'),
                    target_name=row.get('target_genesymbol'),
                    databases=row.get('sources', '').split(';') if 'sources' in row else [],
                    evidence_types=self._extract_evidence_types(row),
                    confidence=self._calculate_confidence(row)
                )
                interactions_list.append(interaction)

            self._interaction_cache = interactions_list

        return self._interaction_cache

    def get_pathway_interactions(
        self,
        pathway_id: str,
        n_hops: int = 1,
        include_complexes: bool = True
    ) -> Tuple[List[InteractionData], Set[str]]:
        """
        Get protein-protein interactions for a specific pathway.

        Args:
            pathway_id: Pathway identifier (e.g., 'R-HSA-1428517' for Reactome)
            n_hops: Number of network hops to expand (1 = direct neighbors)
            include_complexes: Include protein complex information

        Returns:
            Tuple of (interactions list, set of protein identifiers)
        """
        logger.info(f"Querying pathway {pathway_id} with {n_hops} hops")

        # Get pathway proteins
        pathway_proteins = self._get_pathway_proteins(pathway_id)

        if not pathway_proteins:
            logger.warning(f"No proteins found for pathway {pathway_id}")
            return [], set()

        logger.info(f"Found {len(pathway_proteins)} proteins in pathway")

        # Get all interactions
        all_interactions = self.get_all_interactions()

        # Filter interactions involving pathway proteins
        filtered_interactions = []
        proteins_in_network = set(pathway_proteins)

        # Expand network by n hops
        for hop in range(n_hops):
            logger.info(f"Expanding network: hop {hop + 1}/{n_hops}")
            new_proteins = set()

            for interaction in all_interactions:
                source_in = interaction.source in proteins_in_network
                target_in = interaction.target in proteins_in_network

                if source_in or target_in:
                    if interaction not in filtered_interactions:
                        filtered_interactions.append(interaction)

                    if source_in:
                        new_proteins.add(interaction.target)
                    if target_in:
                        new_proteins.add(interaction.source)

            proteins_in_network.update(new_proteins)
            logger.info(f"Network now contains {len(proteins_in_network)} proteins")

        logger.info(f"Final network: {len(filtered_interactions)} interactions, "
                   f"{len(proteins_in_network)} proteins")

        return filtered_interactions, proteins_in_network

    def get_gene_network(
        self,
        gene_symbols: List[str],
        n_hops: int = 1
    ) -> Tuple[List[InteractionData], Set[str]]:
        """
        Get protein-protein interaction network for specific genes.

        Args:
            gene_symbols: List of gene symbols (e.g., ['TP53', 'BRCA1'])
            n_hops: Number of network hops to expand

        Returns:
            Tuple of (interactions list, set of protein identifiers)
        """
        logger.info(f"Building network for genes: {', '.join(gene_symbols)}")

        # Get all interactions
        all_interactions = self.get_all_interactions()

        # Start with query genes
        proteins_in_network = set(gene_symbols)
        filtered_interactions = []

        # Expand network by n hops
        for hop in range(n_hops):
            logger.info(f"Expanding network: hop {hop + 1}/{n_hops}")
            new_proteins = set()

            for interaction in all_interactions:
                source_in = interaction.source in proteins_in_network
                target_in = interaction.target in proteins_in_network

                if source_in or target_in:
                    if interaction not in filtered_interactions:
                        filtered_interactions.append(interaction)

                    if source_in:
                        new_proteins.add(interaction.target)
                    if target_in:
                        new_proteins.add(interaction.source)

            proteins_in_network.update(new_proteins)

        logger.info(f"Network: {len(filtered_interactions)} interactions, "
                   f"{len(proteins_in_network)} proteins")

        return filtered_interactions, proteins_in_network

    def build_networkx_graph(
        self,
        interactions: List[InteractionData],
        proteins: Optional[Set[str]] = None
    ) -> nx.Graph:
        """
        Build a NetworkX graph from interactions.

        Args:
            interactions: List of InteractionData objects
            proteins: Optional set of proteins to highlight

        Returns:
            NetworkX Graph object
        """
        G = nx.Graph()

        # Add edges with attributes
        for interaction in interactions:
            G.add_edge(
                interaction.source,
                interaction.target,
                confidence=interaction.confidence,
                evidence_types=','.join(interaction.evidence_types),
                databases=','.join(interaction.databases)
            )

        # Add node attributes
        if proteins:
            for node in G.nodes():
                G.nodes[node]['in_query'] = node in proteins

        logger.info(f"Built graph with {G.number_of_nodes()} nodes and "
                   f"{G.number_of_edges()} edges")

        return G

    def to_cytoscape_json(
        self,
        interactions: List[InteractionData],
        query_proteins: Optional[Set[str]] = None
    ) -> Dict:
        """
        Convert interactions to Cytoscape.js JSON format.

        Args:
            interactions: List of InteractionData objects
            query_proteins: Set of proteins that were in the original query

        Returns:
            Dictionary in Cytoscape.js format
        """
        # Collect all unique proteins
        proteins = set()
        for interaction in interactions:
            proteins.add(interaction.source)
            proteins.add(interaction.target)

        # Build elements list
        elements = []

        # Add nodes
        for protein in proteins:
            node = {
                'data': {
                    'id': protein,
                    'name': protein,
                    'query_protein': protein in query_proteins if query_proteins else False
                }
            }
            elements.append(node)

        # Add edges
        for idx, interaction in enumerate(interactions):
            edge = {
                'data': {
                    'id': f'e{idx}',
                    'source': interaction.source,
                    'target': interaction.target,
                    'confidence': interaction.confidence,
                    'databases': ', '.join(interaction.databases[:3]),  # Limit for display
                    'evidence': ', '.join(interaction.evidence_types)
                }
            }
            elements.append(edge)

        logger.info(f"Created Cytoscape JSON with {len(proteins)} nodes and "
                   f"{len(interactions)} edges")

        return {'elements': elements}

    def _get_pathway_proteins(self, pathway_id: str) -> Set[str]:
        """
        Get proteins associated with a pathway.

        Args:
            pathway_id: Pathway identifier

        Returns:
            Set of gene symbols
        """
        # For now, we'll use a simple approach with annotations
        # In production, you might want to query specific pathway databases

        try:
            from pypath.omnipath import annotations

            # Try to get pathway annotations
            annot_df = annotations.Annotations.get(
                resources=['Reactome', 'KEGG', 'WikiPathways']
            )

            # Filter for the specific pathway
            pathway_rows = annot_df[annot_df['label'] == pathway_id]

            if len(pathway_rows) > 0:
                proteins = set(pathway_rows['genesymbol'].unique())
                return proteins

        except Exception as e:
            logger.warning(f"Could not fetch pathway annotations: {e}")

        # Fallback: if pathway_id looks like a list of genes, use it directly
        if ',' in pathway_id:
            return set(gene.strip() for gene in pathway_id.split(','))

        return set()

    def _extract_evidence_types(self, row) -> List[str]:
        """Extract evidence types from an interaction row."""
        evidence = []

        # Check for common evidence columns
        if row.get('is_directed'):
            evidence.append('directed')
        if row.get('is_stimulation'):
            evidence.append('stimulation')
        if row.get('is_inhibition'):
            evidence.append('inhibition')

        return evidence if evidence else ['unknown']

    def _calculate_confidence(self, row) -> float:
        """
        Calculate confidence score from interaction data.

        Based on number of supporting databases and evidence types.
        """
        score = 0.5  # Base score

        # Increase score based on number of sources
        if 'sources' in row:
            num_sources = len(row['sources'].split(';'))
            score += min(0.3, num_sources * 0.05)

        # Increase score if consensus
        if row.get('consensus_direction'):
            score += 0.1

        # Increase score if signed (stimulation/inhibition)
        if row.get('is_stimulation') or row.get('is_inhibition'):
            score += 0.1

        return min(1.0, score)
