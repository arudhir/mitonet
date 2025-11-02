"""
Flask web application for interactive PPI network visualization.

Provides a web interface for querying biological network databases
and visualizing protein-protein interaction networks.
"""

import logging
import os
from pathlib import Path
from typing import Dict, List, Optional

from flask import Flask, jsonify, render_template, request, send_from_directory
from flask_cors import CORS

try:
    from mitonet.pypath_query import PyPathQuerier, PYPATH_AVAILABLE
except ImportError:
    PYPATH_AVAILABLE = False
    PyPathQuerier = None

from mitonet.database_query import DatabaseQuerier

logger = logging.getLogger(__name__)

# Create Flask app
app = Flask(
    __name__,
    template_folder='../web/templates',
    static_folder='../web/static'
)
CORS(app)

# Global querier instance (lazy initialization)
_querier = None
_use_pypath = False


def get_querier():
    """Get or create the querier instance (PyPath or Database)."""
    global _querier, _use_pypath

    if _querier is None:
        if PYPATH_AVAILABLE and _use_pypath:
            logger.info("Initializing PyPath querier...")
            _querier = PyPathQuerier(organism='human')
        else:
            logger.info("Initializing Database querier...")
            _querier = DatabaseQuerier(db_path='mitonet.db')

    return _querier


@app.route('/')
def index():
    """Serve the main application page."""
    return render_template('index.html')


@app.route('/api/health', methods=['GET'])
def health_check():
    """Health check endpoint."""
    # Try to get querier to test database connection
    try:
        querier = get_querier()
        backend = 'PyPath' if PYPATH_AVAILABLE and _use_pypath else 'Database'
        return jsonify({
            'status': 'ok',
            'backend': backend,
            'pypath_available': PYPATH_AVAILABLE
        })
    except Exception as e:
        return jsonify({
            'status': 'error',
            'error': str(e)
        }), 500


@app.route('/api/pathway', methods=['POST'])
def query_pathway():
    """
    Query protein-protein interactions for a pathway.

    Request body:
        {
            "pathway_id": "R-HSA-1428517",  // or comma-separated gene list
            "n_hops": 1,                     // optional, default 1
            "include_complexes": true        // optional, default true
        }

    Returns:
        Cytoscape.js formatted network data
    """
    try:
        data = request.get_json()

        if not data or 'pathway_id' not in data:
            return jsonify({'error': 'pathway_id is required'}), 400

        pathway_id = data['pathway_id']
        n_hops = data.get('n_hops', 1)
        include_complexes = data.get('include_complexes', True)

        logger.info(f"Querying pathway: {pathway_id}, n_hops: {n_hops}")

        # Get querier
        querier = get_querier()

        # Query pathway
        interactions, proteins = querier.get_pathway_interactions(
            pathway_id=pathway_id,
            n_hops=n_hops,
            include_complexes=include_complexes
        )

        if not interactions:
            return jsonify({
                'error': 'No interactions found for the given pathway',
                'message': 'Try using comma-separated gene symbols (e.g., "TP53,BRCA1,MDM2")'
            }), 404

        # Convert to Cytoscape format
        cytoscape_data = querier.to_cytoscape_json(interactions, proteins)

        # Add metadata
        response = {
            'data': cytoscape_data,
            'metadata': {
                'pathway_id': pathway_id,
                'n_hops': n_hops,
                'num_proteins': len(proteins),
                'num_interactions': len(interactions)
            }
        }

        logger.info(f"Returning {len(proteins)} proteins and {len(interactions)} interactions")

        return jsonify(response)

    except Exception as e:
        logger.exception(f"Error querying pathway: {e}")
        return jsonify({'error': str(e)}), 500


@app.route('/api/genes', methods=['POST'])
def query_genes():
    """
    Query protein-protein interactions for specific genes.

    Request body:
        {
            "genes": ["TP53", "BRCA1", "MDM2"],  // list of gene symbols
            "n_hops": 1                            // optional, default 1
        }

    Returns:
        Cytoscape.js formatted network data
    """
    try:
        data = request.get_json()

        if not data or 'genes' not in data:
            return jsonify({'error': 'genes is required (list of gene symbols)'}), 400

        genes = data['genes']
        if isinstance(genes, str):
            # Allow comma-separated string
            genes = [g.strip() for g in genes.split(',')]

        n_hops = data.get('n_hops', 1)

        logger.info(f"Querying genes: {genes}, n_hops: {n_hops}")

        # Get querier
        querier = get_querier()

        # Query genes
        interactions, proteins = querier.get_gene_network(
            gene_symbols=genes,
            n_hops=n_hops
        )

        if not interactions:
            return jsonify({
                'error': 'No interactions found for the given genes',
                'message': 'Check gene symbols and try again'
            }), 404

        # Convert to Cytoscape format
        query_proteins = set(genes)
        cytoscape_data = querier.to_cytoscape_json(interactions, query_proteins)

        # Add metadata
        response = {
            'data': cytoscape_data,
            'metadata': {
                'query_genes': genes,
                'n_hops': n_hops,
                'num_proteins': len(proteins),
                'num_interactions': len(interactions)
            }
        }

        logger.info(f"Returning {len(proteins)} proteins and {len(interactions)} interactions")

        return jsonify(response)

    except Exception as e:
        logger.exception(f"Error querying genes: {e}")
        return jsonify({'error': str(e)}), 500


@app.route('/api/examples', methods=['GET'])
def get_examples():
    """Get example queries for users to try."""
    examples = [
        {
            'name': 'TP53 Tumor Suppressor Network',
            'type': 'genes',
            'query': 'TP53,MDM2,MDM4',
            'description': 'Core p53 pathway proteins'
        },
        {
            'name': 'BRCA1/2 DNA Repair Network',
            'type': 'genes',
            'query': 'BRCA1,BRCA2,RAD51,PALB2',
            'description': 'DNA repair and homologous recombination'
        },
        {
            'name': 'Mitochondrial Respiration',
            'type': 'genes',
            'query': 'MT-CO1,MT-CO2,MT-CYB,COX4I1,NDUFS1',
            'description': 'Electron transport chain components'
        },
        {
            'name': 'MAPK Signaling',
            'type': 'genes',
            'query': 'MAP2K1,MAPK1,MAPK3,RAF1,KRAS',
            'description': 'Core MAPK/ERK pathway'
        },
        {
            'name': 'Apoptosis Core',
            'type': 'genes',
            'query': 'BAX,BCL2,CASP3,CASP9,APAF1',
            'description': 'Intrinsic apoptosis pathway'
        }
    ]

    return jsonify({'examples': examples})


def create_app(host: str = '0.0.0.0', port: int = 5000, debug: bool = False):
    """
    Create and configure the Flask application.

    Args:
        host: Host to bind to
        port: Port to bind to
        debug: Enable debug mode

    Returns:
        Configured Flask app
    """
    # Configure logging
    logging.basicConfig(
        level=logging.INFO if not debug else logging.DEBUG,
        format='%(asctime)s - %(name)s - %(levelname)s - %(message)s'
    )

    return app


def run_server(host: str = '0.0.0.0', port: int = 5000, debug: bool = False):
    """
    Run the Flask development server.

    Args:
        host: Host to bind to (default: 0.0.0.0)
        port: Port to bind to (default: 5000)
        debug: Enable debug mode (default: False)
    """
    logger.info(f"Starting MitoNet web server on http://{host}:{port}")
    logger.info("Press Ctrl+C to stop")

    app.run(host=host, port=port, debug=debug)


if __name__ == '__main__':
    run_server(debug=True)
