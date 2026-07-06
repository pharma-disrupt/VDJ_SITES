/**
 * TCR Germline Gene Mapper - Frontend Application
 */

// DOM Elements
const dropZone = document.getElementById('drop-zone');
const fileInput = document.getElementById('file-input');
const browseLink = document.querySelector('.browse-link');
const fileInfo = document.getElementById('file-info');
const uploadSection = document.getElementById('upload-section');
const confirmSection = document.getElementById('confirm-section');
const resultsSection = document.getElementById('results-section');
const processBtn = document.getElementById('process-btn');
const cancelBtn = document.getElementById('cancel-btn');
const loadingDiv = document.getElementById('loading');
const errorMessage = document.getElementById('error-message');
const resultsContent = document.getElementById('results-content');
const chainsGrid = document.getElementById('chains-grid');
const referenceInfoLink = document.getElementById('reference-info-link');
const referenceModal = document.getElementById('reference-modal');
const modalClose = document.querySelector('.modal-close');

// State
let currentFile = null;
let detectedFileType = null;
let detectedMoleculeType = null;

// Initialize event listeners
function init() {
    // File input handling
    browseLink.addEventListener('click', () => fileInput.click());
    fileInput.addEventListener('change', handleFileSelect);
    
    // Drag and drop
    dropZone.addEventListener('dragover', handleDragOver);
    dropZone.addEventListener('dragleave', handleDragLeave);
    dropZone.addEventListener('drop', handleDrop);
    
    // Buttons
    processBtn.addEventListener('click', handleProcess);
    cancelBtn.addEventListener('click', handleCancel);
    
    // Reference info modal
    referenceInfoLink.addEventListener('click', (e) => {
        e.preventDefault();
        showReferenceInfo();
    });
    modalClose.addEventListener('click', hideReferenceModal);
    referenceModal.addEventListener('click', (e) => {
        if (e.target === referenceModal) hideReferenceModal();
    });
    
    // Molecule type change handler
    document.getElementById('molecule-type').addEventListener('change', handleMoleculeTypeChange);
}

function handleDragOver(e) {
    e.preventDefault();
    dropZone.classList.add('dragover');
}

function handleDragLeave(e) {
    e.preventDefault();
    dropZone.classList.remove('dragover');
}

function handleDrop(e) {
    e.preventDefault();
    dropZone.classList.remove('dragover');
    
    const files = e.dataTransfer.files;
    if (files.length > 0) {
        handleFile(files[0]);
    }
}

function handleFileSelect(e) {
    const files = e.target.files;
    if (files.length > 0) {
        handleFile(files[0]);
    }
}

async function handleFile(file) {
    currentFile = file;
    
    // Show file info
    fileInfo.innerHTML = `
        <span class="file-name">📄 ${file.name}</span>
        <span class="file-size">(${formatFileSize(file.size)})</span>
    `;
    fileInfo.classList.remove('hidden');
    
    // Upload for type detection
    try {
        const formData = new FormData();
        formData.append('file', file);
        
        const response = await fetch('/api/upload', {
            method: 'POST',
            body: formData,
        });
        
        if (!response.ok) {
            const error = await response.json();
            throw new Error(error.detail || 'Upload failed');
        }
        
        const data = await response.json();
        detectedFileType = data.detected_file_type;
        detectedMoleculeType = data.detected_molecule_type;
        
        // Update form with detected values
        document.getElementById('file-type').value = detectedFileType;
        
        if (detectedFileType === 'pdb' || detectedFileType === 'mmcif') {
            document.getElementById('molecule-type-group').classList.remove('hidden');
            if (detectedMoleculeType === 'pmhc_complex') {
                document.getElementById('molecule-type').value = 'pmhc_complex';
            } else {
                document.getElementById('molecule-type').value = 'tcr_only';
            }
            handleMoleculeTypeChange();
        } else {
            document.getElementById('molecule-type-group').classList.add('hidden');
        }
        
        // Show confirmation section
        confirmSection.classList.remove('hidden');
        resultsSection.classList.add('hidden');
        
    } catch (error) {
        showError(`Failed to detect file type: ${error.message}`);
    }
}

function handleMoleculeTypeChange() {
    const moleculeType = document.getElementById('molecule-type').value;
    const tcrChainsGroup = document.getElementById('tcr-chains-group');
    
    if (moleculeType === 'pmhc_complex') {
        tcrChainsGroup.classList.remove('hidden');
    } else {
        tcrChainsGroup.classList.add('hidden');
    }
}

async function handleProcess() {
    const fileType = document.getElementById('file-type').value;
    const moleculeType = document.getElementById('molecule-type').value;
    const tcrChains = document.getElementById('tcr-chains').value;
    
    // Hide previous results
    resultsContent.classList.add('hidden');
    errorMessage.classList.add('hidden');
    loadingDiv.classList.remove('hidden');
    
    try {
        const formData = new FormData();
        formData.append('file', currentFile);
        formData.append('file_type', fileType);
        formData.append('molecule_type', moleculeType !== 'auto' ? moleculeType : '');
        formData.append('tcr_chains', tcrChains);
        
        const response = await fetch('/api/process', {
            method: 'POST',
            body: formData,
        });
        
        if (!response.ok) {
            const error = await response.json();
            throw new Error(error.detail || 'Processing failed');
        }
        
        const data = await response.json();
        displayResults(data);
        
    } catch (error) {
        showError(error.message);
    } finally {
        loadingDiv.classList.add('hidden');
    }
}

function handleCancel() {
    confirmSection.classList.add('hidden');
    fileInfo.classList.add('hidden');
    fileInput.value = '';
    currentFile = null;
}

function displayResults(data) {
    resultsSection.classList.remove('hidden');
    confirmSection.classList.add('hidden');
    resultsContent.classList.remove('hidden');
    
    // Summary
    document.getElementById('result-file-type').textContent = 
        data.file_type ? data.file_type.toUpperCase() : 'N/A';
    document.getElementById('result-molecule-type').textContent = 
        data.molecule_type ? data.molecule_type.replace('_', ' ') : 'N/A';
    document.getElementById('result-chain-count').textContent = 
        data.chains ? data.chains.length : 0;
    
    // Warnings
    const warningsContainer = document.getElementById('warnings-container');
    const warningsList = document.getElementById('warnings-list');
    
    if (data.warnings && data.warnings.length > 0) {
        warningsContainer.classList.remove('hidden');
        warningsList.innerHTML = data.warnings.map(w => `<li>${w}</li>`).join('');
    } else {
        warningsContainer.classList.add('hidden');
    }
    
    // Chain results
    chainsGrid.innerHTML = '';
    
    if (data.chains && data.chains.length > 0) {
        data.chains.forEach(chain => {
            const chainCard = createChainCard(chain);
            chainsGrid.appendChild(chainCard);
        });
    } else {
        chainsGrid.innerHTML = '<p>No chains were successfully processed.</p>';
    }
}

function createChainCard(chain) {
    const card = document.createElement('div');
    card.className = 'chain-card';
    
    const chainTypeBadge = chain.chain_type 
        ? `<span class="chain-type-badge">${chain.chain_type}</span>` 
        : '';
    
    const dGeneInfo = chain.d_gene 
        ? `<div class="gene-item">
             <div class="label">D Gene</div>
             <div class="value">${chain.d_gene} (${chain.d_confidence})</div>
           </div>`
        : `<div class="gene-item">
             <div class="label">D Gene</div>
             <div class="value">N/A</div>
           </div>`;
    
    const notesHtml = chain.notes && chain.notes.length > 0
        ? `<div class="notes-list">
             ${chain.notes.map(note => `<div class="note-item">${note}</div>`).join('')}
           </div>`
        : '';
    
    card.innerHTML = `
        <h4>
            Chain ${chain.chain_id}
            ${chainTypeBadge}
        </h4>
        <div class="gene-results">
            <div class="gene-item">
                <div class="label">V Gene</div>
                <div class="value">${chain.v_gene}${chain.v_allele}</div>
            </div>
            <div class="gene-item">
                <div class="label">V Identity</div>
                <div class="value">${chain.v_identity_pct}%</div>
            </div>
            <div class="gene-item">
                <div class="label">J Gene</div>
                <div class="value">${chain.j_gene}${chain.j_allele}</div>
            </div>
            <div class="gene-item">
                <div class="label">J Identity</div>
                <div class="value">${chain.j_identity_pct}%</div>
            </div>
            ${dGeneInfo}
            <div class="gene-item">
                <div class="label">C Gene</div>
                <div class="value">${chain.c_gene}</div>
            </div>
        </div>
        <div class="cdr3-section">
            <div class="label">CDR3 Sequence</div>
            <div class="cdr3-sequence">${chain.cdr3_sequence || 'Not determined'}</div>
        </div>
        ${notesHtml}
    `;
    
    return card;
}

function showError(message) {
    errorMessage.textContent = message;
    errorMessage.classList.remove('hidden');
    loadingDiv.classList.add('hidden');
    resultsSection.classList.remove('hidden');
}

async function showReferenceInfo() {
    try {
        const response = await fetch('/api/reference-info');
        if (!response.ok) throw new Error('Failed to load reference info');
        
        const data = await response.json();
        
        document.getElementById('reference-info-content').innerHTML = `
            <p><strong>Source:</strong> ${data.source}</p>
            <p><strong>V Genes:</strong> ${data.v_gene_count}</p>
            <p><strong>J Genes:</strong> ${data.j_gene_count}</p>
            <p><strong>C Genes:</strong> ${data.c_gene_count}</p>
            <hr style="margin: 1rem 0; border: none; border-top: 1px solid var(--border-color);">
            <p style="font-size: 0.875rem; color: var(--text-secondary);">
                Note: This demo uses exemplar sequences. For production use, 
                download the full IMGT/GENE-DB database after registration.
            </p>
        `;
        
        referenceModal.classList.remove('hidden');
    } catch (error) {
        showError(`Failed to load reference info: ${error.message}`);
    }
}

function hideReferenceModal() {
    referenceModal.classList.add('hidden');
}

function formatFileSize(bytes) {
    if (bytes < 1024) return bytes + ' B';
    if (bytes < 1024 * 1024) return (bytes / 1024).toFixed(1) + ' KB';
    return (bytes / (1024 * 1024)).toFixed(1) + ' MB';
}

// Initialize on DOM ready
document.addEventListener('DOMContentLoaded', init);
