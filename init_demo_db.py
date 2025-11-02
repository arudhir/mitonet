#!/usr/bin/env python3
"""
Initialize a demo database with sample protein-protein interactions.

This creates a small database with well-known protein interactions for
demonstrating the web visualization interface.
"""

import logging
from pathlib import Path

from mitonet.database import MitoNetDatabase, Protein, Interaction, DataSource

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)


def create_demo_database(db_path: str = 'mitonet.db'):
    """Create a demo database with sample interactions."""

    logger.info(f"Creating demo database: {db_path}")

    # Initialize database
    db = MitoNetDatabase(db_path)
    db.initialize_db()

    session = db.get_session()

    try:
        # Create demo data source
        demo_source = DataSource(
            name='Demo',
            version='1.0',
            file_path='demo',
            file_hash='demo',
            source_metadata={'description': 'Demo protein interactions for testing'}
        )
        session.add(demo_source)
        session.flush()

        # Sample proteins from well-known pathways
        proteins_data = [
            # p53 pathway
            ('P04637', 'TP53', 'Tumor protein p53', True, True, 0.95),
            ('Q00987', 'MDM2', 'E3 ubiquitin-protein ligase Mdm2', False, True, 0.90),
            ('O15151', 'MDM4', 'Protein Mdm4', False, True, 0.85),
            ('Q16695', 'CDKN1A', 'Cyclin-dependent kinase inhibitor 1', False, True, 0.80),

            # DNA repair (BRCA)
            ('P38398', 'BRCA1', 'Breast cancer type 1 susceptibility protein', False, True, 0.90),
            ('P51587', 'BRCA2', 'Breast cancer type 2 susceptibility protein', False, True, 0.90),
            ('Q99944', 'PALB2', 'Partner and localizer of BRCA2', False, True, 0.85),
            ('Q06609', 'RAD51', 'DNA repair protein RAD51 homolog 1', False, True, 0.80),

            # Mitochondrial proteins
            ('P49821', 'NDUFV1', 'NADH dehydrogenase [ubiquinone] flavoprotein 1', True, True, 0.85),
            ('O75380', 'NDUFB7', 'NADH dehydrogenase [ubiquinone] 1 beta subcomplex subunit 7', True, True, 0.80),
            ('P56556', 'NDUFA7', 'NADH dehydrogenase [ubiquinone] 1 alpha subcomplex subunit 7', True, True, 0.80),
            ('P19404', 'NDUFV2', 'NADH dehydrogenase [ubiquinone] flavoprotein 2', True, True, 0.85),

            # MAPK pathway
            ('P04049', 'RAF1', 'RAF proto-oncogene serine/threonine-protein kinase', False, True, 0.90),
            ('P07948', 'LYN', 'Tyrosine-protein kinase Lyn', False, True, 0.85),
            ('Q02750', 'MAP2K1', 'Dual specificity mitogen-activated protein kinase kinase 1', False, True, 0.90),
            ('P27361', 'MAPK3', 'Mitogen-activated protein kinase 3 (ERK1)', False, True, 0.90),
            ('P28482', 'MAPK1', 'Mitogen-activated protein kinase 1 (ERK2)', False, True, 0.90),

            # Apoptosis
            ('Q07812', 'BAX', 'Apoptosis regulator BAX', True, True, 0.90),
            ('P10415', 'BCL2', 'Apoptosis regulator Bcl-2', True, False, 0.90),
            ('P42574', 'CASP3', 'Caspase-3', False, True, 0.85),
            ('P55211', 'CASP9', 'Caspase-9', False, True, 0.85),
            ('O14727', 'APAF1', 'Apoptotic protease-activating factor 1', False, True, 0.80),
        ]

        proteins = {}
        for uniprot_id, gene_symbol, description, is_mito, is_muscle, priority in proteins_data:
            protein = Protein(
                uniprot_id=uniprot_id,
                gene_symbol=gene_symbol,
                gene_description=description,
                is_mitochondrial=is_mito,
                is_muscle_expressed=is_muscle,
                priority_score=priority
            )
            session.add(protein)
            proteins[gene_symbol] = protein

        session.flush()

        logger.info(f"Added {len(proteins)} proteins")

        # Create interactions
        interactions_data = [
            # p53 pathway interactions
            ('TP53', 'MDM2', 0.95, 'experimental'),
            ('TP53', 'MDM4', 0.90, 'experimental'),
            ('TP53', 'CDKN1A', 0.90, 'experimental'),
            ('MDM2', 'MDM4', 0.80, 'experimental'),

            # BRCA interactions
            ('BRCA1', 'BRCA2', 0.85, 'experimental'),
            ('BRCA1', 'PALB2', 0.90, 'experimental'),
            ('BRCA2', 'PALB2', 0.95, 'experimental'),
            ('BRCA2', 'RAD51', 0.90, 'experimental'),
            ('PALB2', 'RAD51', 0.80, 'experimental'),

            # p53-BRCA crosstalk
            ('TP53', 'BRCA1', 0.85, 'experimental'),
            ('TP53', 'BRCA2', 0.75, 'database'),

            # Mitochondrial complex I
            ('NDUFV1', 'NDUFV2', 0.90, 'experimental'),
            ('NDUFV1', 'NDUFB7', 0.85, 'experimental'),
            ('NDUFV1', 'NDUFA7', 0.85, 'experimental'),
            ('NDUFV2', 'NDUFB7', 0.80, 'experimental'),
            ('NDUFA7', 'NDUFB7', 0.80, 'experimental'),

            # MAPK pathway
            ('RAF1', 'MAP2K1', 0.95, 'experimental'),
            ('MAP2K1', 'MAPK3', 0.95, 'experimental'),
            ('MAP2K1', 'MAPK1', 0.95, 'experimental'),
            ('MAPK3', 'MAPK1', 0.70, 'database'),

            # Apoptosis
            ('BAX', 'BCL2', 0.95, 'experimental'),
            ('BAX', 'CASP3', 0.80, 'database'),
            ('CASP9', 'CASP3', 0.90, 'experimental'),
            ('APAF1', 'CASP9', 0.95, 'experimental'),

            # Cross-pathway interactions
            ('TP53', 'BAX', 0.90, 'experimental'),
            ('TP53', 'BCL2', 0.80, 'experimental'),
            ('TP53', 'APAF1', 0.75, 'database'),
            ('BCL2', 'APAF1', 0.80, 'experimental'),
        ]

        for gene1, gene2, confidence, evidence in interactions_data:
            if gene1 in proteins and gene2 in proteins:
                interaction = Interaction(
                    protein1_id=proteins[gene1].id,
                    protein2_id=proteins[gene2].id,
                    confidence_score=confidence,
                    evidence_type=evidence,
                    source_id=demo_source.id
                )
                session.add(interaction)

        session.commit()

        logger.info(f"Added {len(interactions_data)} interactions")

        # Print statistics
        stats = db.get_statistics()
        logger.info("\n=== Demo Database Created ===")
        logger.info(f"Proteins: {stats['num_proteins']}")
        logger.info(f"  - Mitochondrial: {stats['num_mitochondrial']}")
        logger.info(f"  - Muscle-expressed: {stats['num_muscle_expressed']}")
        logger.info(f"Interactions: {stats['num_interactions']}")
        logger.info("=" * 30)

    except Exception as e:
        session.rollback()
        logger.error(f"Error creating demo database: {e}")
        raise
    finally:
        session.close()


if __name__ == '__main__':
    import sys

    db_path = sys.argv[1] if len(sys.argv) > 1 else 'mitonet.db'
    create_demo_database(db_path)
    print(f"\n✅ Demo database created successfully: {db_path}")
    print("\nYou can now start the web server with:")
    print("  mitonet web")
