"""
Database-based network query module.

This module provides functionality to query the MitoNet database directly
for protein-protein interaction networks, as an alternative to PyPath.
"""

import logging
from typing import Dict, List, Optional, Set, Tuple
from dataclasses import dataclass
import networkx as nx
from sqlalchemy import or_

from .database import MitoNetDatabase, Protein, Interaction, ProteinAlias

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


class DatabaseQuerier:
    """
    Query MitoNet database for protein-protein interaction networks.

    Provides methods to retrieve protein-protein interactions by:
    - Gene symbols
    - UniProt IDs
    - Network expansion (N-hop neighbors)
    """

    def __init__(self, db_path: str = 'mitonet.db'):
        """
        Initialize the database querier.

        Args:
            db_path: Path to MitoNet database file
        """
        self.db = MitoNetDatabase(db_path)
        logger.info(f"Initialized DatabaseQuerier with database: {db_path}")

    def get_gene_network(
        self,
        gene_symbols: List[str],
        n_hops: int = 1,
        min_confidence: float = 0.4
    ) -> Tuple[List[InteractionData], Set[str]]:
        """
        Get protein-protein interaction network for specific genes.

        Args:
            gene_symbols: List of gene symbols (e.g., ['TP53', 'BRCA1'])
            n_hops: Number of network hops to expand
            min_confidence: Minimum confidence threshold

        Returns:
            Tuple of (interactions list, set of protein identifiers)
        """
        logger.info(f"Building network for genes: {', '.join(gene_symbols)}")

        session = self.db.get_session()

        try:
            # Find proteins by gene symbols
            query_proteins = session.query(Protein).filter(
                Protein.gene_symbol.in_(gene_symbols)
            ).all()

            if not query_proteins:
                logger.warning(f"No proteins found for genes: {gene_symbols}")
                return [], set()

            logger.info(f"Found {len(query_proteins)} query proteins")

            # Get protein IDs
            protein_ids = {p.uniprot_id for p in query_proteins}
            query_gene_symbols = {p.gene_symbol for p in query_proteins if p.gene_symbol}

            # Expand network by N hops
            all_protein_ids = set(protein_ids)
            interactions_list = []
            seen_interactions = set()

            for hop in range(n_hops):
                logger.info(f"Expanding network: hop {hop + 1}/{n_hops}")

                # Query interactions involving current proteins
                interactions = session.query(Interaction).filter(
                    or_(
                        Interaction.protein1_id.in_(all_protein_ids),
                        Interaction.protein2_id.in_(all_protein_ids)
                    ),
                    Interaction.confidence_score >= min_confidence
                ).all()

                logger.info(f"Found {len(interactions)} interactions in hop {hop + 1}")

                new_protein_ids = set()

                for interaction in interactions:
                    # Create unique key for interaction
                    key = tuple(sorted([interaction.protein1_id, interaction.protein2_id]))

                    if key not in seen_interactions:
                        seen_interactions.add(key)

                        # Get protein objects
                        protein1 = session.query(Protein).filter_by(
                            uniprot_id=interaction.protein1_id
                        ).first()
                        protein2 = session.query(Protein).filter_by(
                            uniprot_id=interaction.protein2_id
                        ).first()

                        if protein1 and protein2:
                            interaction_data = InteractionData(
                                source=protein1.gene_symbol or protein1.uniprot_id,
                                target=protein2.gene_symbol or protein2.uniprot_id,
                                source_name=protein1.gene_symbol,
                                target_name=protein2.gene_symbol,
                                confidence=interaction.confidence_score or 0.5,
                                evidence_types=[interaction.evidence_type] if interaction.evidence_type else [],
                                databases=[interaction.source.name] if interaction.source else []
                            )
                            interactions_list.append(interaction_data)

                        # Add new proteins for next hop
                        if interaction.protein1_id in all_protein_ids:
                            new_protein_ids.add(interaction.protein2_id)
                        if interaction.protein2_id in all_protein_ids:
                            new_protein_ids.add(interaction.protein1_id)

                # Update protein set for next hop
                all_protein_ids.update(new_protein_ids)

            logger.info(f"Final network: {len(interactions_list)} interactions, "
                       f"{len(all_protein_ids)} proteins")

            # Get all protein gene symbols
            all_proteins = session.query(Protein).filter(
                Protein.uniprot_id.in_(all_protein_ids)
            ).all()

            protein_names = {p.gene_symbol or p.uniprot_id for p in all_proteins}

            return interactions_list, protein_names

        finally:
            session.close()

    def get_pathway_interactions(
        self,
        pathway_id: str,
        n_hops: int = 1,
        min_confidence: float = 0.4,
        include_complexes: bool = True
    ) -> Tuple[List[InteractionData], Set[str]]:
        """
        Get protein-protein interactions for a specific pathway.

        Since we don't have pathway annotations in the basic database,
        this treats the pathway_id as a comma-separated list of gene symbols.

        Args:
            pathway_id: Comma-separated gene list (e.g., 'TP53,MDM2,BRCA1')
            n_hops: Number of network hops to expand
            min_confidence: Minimum confidence threshold
            include_complexes: Placeholder for compatibility

        Returns:
            Tuple of (interactions list, set of protein identifiers)
        """
        # Parse gene list
        if ',' in pathway_id:
            gene_symbols = [g.strip().upper() for g in pathway_id.split(',')]
        else:
            gene_symbols = [pathway_id.strip().upper()]

        logger.info(f"Treating pathway query as gene list: {gene_symbols}")

        return self.get_gene_network(gene_symbols, n_hops, min_confidence)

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

    def get_statistics(self) -> Dict:
        """Get database statistics."""
        return self.db.get_statistics()
