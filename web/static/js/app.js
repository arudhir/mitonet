// MitoNet Application
// Handles network queries and Cytoscape.js visualization

// Global variables
let cy = null;
let currentNetwork = null;

// API base URL (adjust if needed)
const API_BASE = window.location.origin;

// Initialize application
document.addEventListener('DOMContentLoaded', function() {
    console.log('MitoNet application starting...');

    // Initialize Cytoscape
    initializeCytoscape();

    // Setup event listeners
    setupEventListeners();

    // Load examples
    loadExamples();

    // Check API health
    checkHealth();

    console.log('MitoNet application ready!');
});

/**
 * Initialize Cytoscape visualization
 */
function initializeCytoscape() {
    cy = cytoscape({
        container: document.getElementById('cy'),

        style: [
            // Node styles
            {
                selector: 'node',
                style: {
                    'background-color': '#667eea',
                    'label': 'data(name)',
                    'width': 40,
                    'height': 40,
                    'font-size': 12,
                    'text-valign': 'center',
                    'text-halign': 'center',
                    'color': '#333',
                    'text-outline-width': 2,
                    'text-outline-color': '#fff',
                    'overlay-padding': 6,
                    'z-index': 10
                }
            },
            // Query protein nodes (highlighted)
            {
                selector: 'node[query_protein = true]',
                style: {
                    'background-color': '#f093fb',
                    'width': 50,
                    'height': 50,
                    'font-size': 14,
                    'font-weight': 'bold',
                    'border-width': 3,
                    'border-color': '#764ba2'
                }
            },
            // Edge styles
            {
                selector: 'edge',
                style: {
                    'width': 2,
                    'line-color': '#bbb',
                    'target-arrow-color': '#bbb',
                    'curve-style': 'bezier',
                    'opacity': 0.6
                }
            },
            // High confidence edges
            {
                selector: 'edge[confidence > 0.7]',
                style: {
                    'width': 3,
                    'line-color': '#667eea',
                    'opacity': 0.8
                }
            },
            // Selected elements
            {
                selector: ':selected',
                style: {
                    'background-color': '#764ba2',
                    'line-color': '#764ba2',
                    'target-arrow-color': '#764ba2',
                    'border-width': 3,
                    'border-color': '#764ba2'
                }
            },
            // Hover effects
            {
                selector: 'node:active',
                style: {
                    'overlay-opacity': 0.2,
                    'overlay-color': '#764ba2'
                }
            }
        ],

        layout: {
            name: 'cose-bilkent',
            animate: true,
            animationDuration: 1000,
            nodeDimensionsIncludeLabels: true,
            randomize: false,
            quality: 'default'
        }
    });

    // Setup node interaction
    cy.on('tap', 'node', function(evt) {
        const node = evt.target;
        showNodeInfo(node);
    });

    cy.on('tap', function(evt) {
        if (evt.target === cy) {
            hideNodeInfo();
        }
    });

    console.log('Cytoscape initialized');
}

/**
 * Setup event listeners
 */
function setupEventListeners() {
    // Query button
    document.getElementById('queryBtn').addEventListener('click', handleQuery);

    // Enter key in input
    document.getElementById('queryInput').addEventListener('keypress', function(e) {
        if (e.key === 'Enter') {
            handleQuery();
        }
    });

    // Clear button
    document.getElementById('clearBtn').addEventListener('click', clearNetwork);

    // Examples button
    document.getElementById('examplesBtn').addEventListener('click', showExamplesModal);

    // Modal close
    document.querySelector('.close').addEventListener('click', hideExamplesModal);
    window.addEventListener('click', function(e) {
        const modal = document.getElementById('examplesModal');
        if (e.target === modal) {
            hideExamplesModal();
        }
    });

    // Query type change
    document.getElementById('queryType').addEventListener('change', function(e) {
        const label = document.querySelector('label[for="queryInput"]');
        if (e.target.value === 'genes') {
            label.textContent = 'Enter Gene Symbols (comma-separated):';
            document.getElementById('queryInput').placeholder = 'e.g., TP53,BRCA1,MDM2';
        } else {
            label.textContent = 'Enter Pathway ID or Gene List:';
            document.getElementById('queryInput').placeholder = 'e.g., R-HSA-1428517 or TP53,BRCA1';
        }
    });
}

/**
 * Handle network query
 */
async function handleQuery() {
    const queryType = document.getElementById('queryType').value;
    const queryInput = document.getElementById('queryInput').value.trim();
    const nHops = parseInt(document.getElementById('nHops').value);

    if (!queryInput) {
        showStatus('Please enter a query', 'error');
        return;
    }

    // Disable button during query
    const btn = document.getElementById('queryBtn');
    btn.disabled = true;
    btn.textContent = 'Querying...';

    showStatus('Fetching network data from PyPath...', 'info');

    try {
        let response;

        if (queryType === 'genes') {
            // Parse gene list
            const genes = queryInput.split(',').map(g => g.trim()).filter(g => g);

            response = await fetch(`${API_BASE}/api/genes`, {
                method: 'POST',
                headers: {
                    'Content-Type': 'application/json'
                },
                body: JSON.stringify({
                    genes: genes,
                    n_hops: nHops
                })
            });
        } else {
            // Pathway query
            response = await fetch(`${API_BASE}/api/pathway`, {
                method: 'POST',
                headers: {
                    'Content-Type': 'application/json'
                },
                body: JSON.stringify({
                    pathway_id: queryInput,
                    n_hops: nHops
                })
            });
        }

        if (!response.ok) {
            const error = await response.json();
            throw new Error(error.error || 'Query failed');
        }

        const result = await response.json();
        currentNetwork = result;

        // Load network into Cytoscape
        loadNetwork(result.data);

        // Update statistics
        updateNetworkStats(result.metadata);

        showStatus(`Network loaded: ${result.metadata.num_proteins} proteins, ${result.metadata.num_interactions} interactions`, 'success');

    } catch (error) {
        console.error('Query error:', error);
        showStatus(`Error: ${error.message}`, 'error');
    } finally {
        btn.disabled = false;
        btn.textContent = 'Query Network';
    }
}

/**
 * Load network data into Cytoscape
 */
function loadNetwork(data) {
    cy.elements().remove();
    cy.add(data.elements);

    // Apply layout
    applyLayout('cose-bilkent');

    // Show network info panel
    document.getElementById('networkInfo').style.display = 'block';

    console.log(`Loaded network: ${cy.nodes().length} nodes, ${cy.edges().length} edges`);
}

/**
 * Apply layout to network
 */
function applyLayout(layoutName) {
    let layoutOptions = {
        name: layoutName,
        animate: true,
        animationDuration: 1000
    };

    // Specific options for different layouts
    if (layoutName === 'cose-bilkent') {
        layoutOptions = {
            ...layoutOptions,
            nodeDimensionsIncludeLabels: true,
            randomize: false,
            quality: 'default',
            idealEdgeLength: 100,
            nodeRepulsion: 4500,
            gravity: 0.25,
            numIter: 2500
        };
    } else if (layoutName === 'concentric') {
        layoutOptions = {
            ...layoutOptions,
            concentric: function(node) {
                return node.data('query_protein') ? 10 : node.degree();
            },
            levelWidth: function() {
                return 2;
            }
        };
    }

    cy.layout(layoutOptions).run();
    console.log(`Applied ${layoutName} layout`);
}

/**
 * Update network statistics display
 */
function updateNetworkStats(metadata) {
    document.getElementById('numProteins').textContent = metadata.num_proteins || cy.nodes().length;
    document.getElementById('numInteractions').textContent = metadata.num_interactions || cy.edges().length;

    if (metadata.query_genes) {
        document.getElementById('queryGenes').textContent = metadata.query_genes.join(', ');
    } else if (metadata.pathway_id) {
        document.getElementById('queryGenes').textContent = metadata.pathway_id;
    }
}

/**
 * Show node information panel
 */
function showNodeInfo(node) {
    const data = node.data();
    const degree = node.degree();
    const neighbors = node.neighborhood('node').length;

    const infoHtml = `
        <h4>${data.name}</h4>
        <div class="info-row">
            <span class="info-label">Type:</span>
            <span class="info-value">${data.query_protein ? 'Query Protein' : 'Neighbor'}</span>
        </div>
        <div class="info-row">
            <span class="info-label">Degree:</span>
            <span class="info-value">${degree}</span>
        </div>
        <div class="info-row">
            <span class="info-label">Neighbors:</span>
            <span class="info-value">${neighbors}</span>
        </div>
        ${data.id !== data.name ? `
        <div class="info-row">
            <span class="info-label">ID:</span>
            <span class="info-value">${data.id}</span>
        </div>
        ` : ''}
    `;

    const infoPanel = document.getElementById('nodeInfo');
    infoPanel.innerHTML = infoHtml;
    infoPanel.classList.add('visible');
}

/**
 * Hide node information panel
 */
function hideNodeInfo() {
    document.getElementById('nodeInfo').classList.remove('visible');
}

/**
 * Clear the network
 */
function clearNetwork() {
    cy.elements().remove();
    currentNetwork = null;
    document.getElementById('networkInfo').style.display = 'none';
    hideNodeInfo();
    showStatus('Network cleared', 'info');
}

/**
 * Show status message
 */
function showStatus(message, type = 'info') {
    const statusEl = document.getElementById('status');
    statusEl.textContent = message;
    statusEl.className = `status-message ${type}`;

    // Auto-hide after 5 seconds
    setTimeout(() => {
        statusEl.className = 'status-message';
        statusEl.textContent = '';
    }, 5000);
}

/**
 * Load examples from API
 */
async function loadExamples() {
    try {
        const response = await fetch(`${API_BASE}/api/examples`);
        const data = await response.json();

        const examplesList = document.getElementById('examplesList');
        examplesList.innerHTML = data.examples.map(ex => `
            <div class="example-item" data-query="${ex.query}" data-type="${ex.type}">
                <h4>${ex.name}</h4>
                <p>${ex.description}</p>
                <code>${ex.query}</code>
            </div>
        `).join('');

        // Add click handlers
        examplesList.querySelectorAll('.example-item').forEach(item => {
            item.addEventListener('click', function() {
                document.getElementById('queryInput').value = this.dataset.query;
                document.getElementById('queryType').value = this.dataset.type;
                hideExamplesModal();
                handleQuery();
            });
        });

    } catch (error) {
        console.error('Failed to load examples:', error);
    }
}

/**
 * Show examples modal
 */
function showExamplesModal() {
    document.getElementById('examplesModal').classList.add('show');
}

/**
 * Hide examples modal
 */
function hideExamplesModal() {
    document.getElementById('examplesModal').classList.remove('show');
}

/**
 * Export network as PNG
 */
function exportPNG() {
    if (!cy || cy.elements().length === 0) {
        showStatus('No network to export', 'error');
        return;
    }

    const png = cy.png({
        full: true,
        scale: 2,
        bg: '#ffffff'
    });

    // Download
    const link = document.createElement('a');
    link.href = png;
    link.download = 'mitonet_network.png';
    link.click();

    showStatus('Network exported as PNG', 'success');
}

/**
 * Export network as JSON
 */
function exportJSON() {
    if (!currentNetwork) {
        showStatus('No network to export', 'error');
        return;
    }

    const dataStr = JSON.stringify(currentNetwork, null, 2);
    const dataBlob = new Blob([dataStr], { type: 'application/json' });

    const link = document.createElement('a');
    link.href = URL.createObjectURL(dataBlob);
    link.download = 'mitonet_network.json';
    link.click();

    showStatus('Network exported as JSON', 'success');
}

/**
 * Check API health
 */
async function checkHealth() {
    try {
        const response = await fetch(`${API_BASE}/api/health`);
        const data = await response.json();

        if (data.status === 'ok') {
            console.log('API health check passed');
            if (!data.pypath_available) {
                showStatus('Warning: PyPath is not installed. Some features may not work.', 'warning');
            }
        } else {
            showStatus('API health check failed', 'error');
        }
    } catch (error) {
        console.error('Health check failed:', error);
        showStatus('Cannot connect to API server', 'error');
    }
}
