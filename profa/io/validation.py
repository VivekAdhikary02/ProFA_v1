"""
Utility functions for ProFA.
Contains helper functions for validation, logging, and data processing.
"""

import logging
import os
import re
from typing import Dict, Any
from datetime import datetime

def setup_logging():
    """Setup logging configuration for the application"""
    
    # Create logs directory if it doesn't exist
    log_dir = "logs"
    if not os.path.exists(log_dir):
        os.makedirs(log_dir)
    
    # Configure logging
    log_filename = os.path.join(log_dir, f"pdb_analysis_{datetime.now().strftime('%Y%m%d')}.log")
    
    logging.basicConfig(
        level=logging.INFO,
        format='%(asctime)s - %(name)s - %(levelname)s - %(message)s',
        handlers=[
            logging.FileHandler(log_filename),
            logging.StreamHandler()
        ]
    )
    
    # Set specific loggers
    logging.getLogger('matplotlib').setLevel(logging.WARNING)
    logging.getLogger('PIL').setLevel(logging.WARNING)

def validate_pdb_file(pdb_content: str) -> Dict[str, Any]:
    """
    Validate PDB file format and content
    
    Args:
        pdb_content: Raw PDB file content as string
        
    Returns:
        Dictionary containing validation results
    """
    
    validation_result = {
        'valid': False,
        'errors': [],
        'warnings': [],
        'statistics': {}
    }
    
    try:
        lines = pdb_content.strip().split('\n')
        
        if not lines:
            validation_result['errors'].append("Empty file")
            return validation_result
        
        # Check for required records
        has_atom_records = False
        has_header = False
        header_line = None
        atom_count = 0
        residue_count = 0
        chain_count = 0
        chains = set()
        
        # Line-by-line validation
        for line_num, line in enumerate(lines, 1):
            # Check line length (PDB format should not exceed 80 characters)
            if len(line) > 80:
                validation_result['warnings'].append(f"Line {line_num}: Exceeds 80 characters")
            
            # Check record types
            if line.startswith('HEADER'):
                has_header = True
                header_line = line
                
                # Validate header format
                if not validate_header_line(line):
                    validation_result['warnings'].append(f"Line {line_num}: Invalid HEADER format")
            
            elif line.startswith('ATOM  ') or line.startswith('HETATM'):
                if line.startswith('ATOM  '):
                    has_atom_records = True
                atom_count += 1
                
                # Validate ATOM record
                atom_validation = validate_atom_record(line, line_num)
                if not atom_validation['valid']:
                    validation_result['errors'].extend(atom_validation['errors'])
                
                # Extract chain information
                if len(line) > 21:
                    chain_id = line[21]
                    chains.add(chain_id)
            
            elif line.startswith('TER   '):
                residue_count += 1
        
        # Check essential requirements
        if not has_atom_records:
            validation_result['errors'].append("No ATOM records found")
        
        if not has_header:
            validation_result['warnings'].append("No HEADER record found")
        
        # Check for reasonable atom count
        if atom_count < 10:
            validation_result['warnings'].append("Very few atoms found - possible truncated file")
        
        # Statistics
        validation_result['statistics'] = {
            'total_lines': len(lines),
            'atom_records': atom_count,
            'unique_chains': len(chains),
            'chain_ids': list(chains)
        }
        
        # Final validation decision
        if not validation_result['errors']:
            validation_result['valid'] = True
        
        return validation_result
        
    except Exception as e:
        validation_result['errors'].append(f"Validation error: {str(e)}")
        return validation_result

def validate_header_line(header_line: str) -> bool:
    """Validate HEADER record format"""
    
    try:
        # HEADER record should be at least 62 characters
        if len(header_line) < 62:
            return False
        
        # Check date format (positions 50-59)
        date_part = header_line[50:59]
        date_pattern = r'\d{2}-[A-Z]{3}-\d{2}'
        
        if not re.match(date_pattern, date_part):
            return False
        
        # Check PDB ID format (positions 62-66)
        if len(header_line) >= 66:
            pdb_id = header_line[62:66]
            if not re.match(r'^[0-9][A-Z0-9]{3}$', pdb_id):
                return False
        
        return True
        
    except Exception:
        return False

def validate_atom_record(atom_line: str, line_number: int) -> Dict[str, Any]:
    """Validate ATOM/HETATM record format"""
    
    result = {'valid': True, 'errors': []}
    
    try:
        # Check minimum length
        if len(atom_line) < 54:
            result['valid'] = False
            result['errors'].append(f"Line {line_number}: ATOM record too short")
            return result
        
        # Validate atom serial number (columns 7-11)
        try:
            serial = int(atom_line[6:11].strip())
            if serial <= 0:
                result['errors'].append(f"Line {line_number}: Invalid atom serial number")
        except ValueError:
            result['errors'].append(f"Line {line_number}: Non-numeric atom serial number")
        
        # Validate coordinates (columns 31-54)
        try:
            x = float(atom_line[30:38].strip())
            y = float(atom_line[38:46].strip())
            z = float(atom_line[46:54].strip())
            
            # Check for reasonable coordinate values
            if abs(x) > 999 or abs(y) > 999 or abs(z) > 999:
                result['errors'].append(f"Line {line_number}: Unreasonable coordinate values")
                
        except ValueError:
            result['errors'].append(f"Line {line_number}: Invalid coordinate format")
        
        # Validate occupancy and B-factor if present (blank fields are allowed)
        occupancy_field = atom_line[54:60].strip()
        if occupancy_field:
            try:
                occupancy = float(occupancy_field)
                if occupancy < 0 or occupancy > 1:
                    result['errors'].append(f"Line {line_number}: Invalid occupancy value")
            except ValueError:
                result['errors'].append(f"Line {line_number}: Invalid occupancy format")
        
        bfactor_field = atom_line[60:66].strip()
        if bfactor_field:
            try:
                bfactor = float(bfactor_field)
                if bfactor < 0:
                    result['errors'].append(f"Line {line_number}: Negative B-factor")
            except ValueError:
                result['errors'].append(f"Line {line_number}: Invalid B-factor format")
        
        # Validate residue name (columns 18-20)
        residue_name = atom_line[17:20].strip()
        if not residue_name:
            result['errors'].append(f"Line {line_number}: Missing residue name")
        
        if result['errors']:
            result['valid'] = False
        
        return result
        
    except Exception as e:
        result['valid'] = False
        result['errors'].append(f"Line {line_number}: Validation error: {str(e)}")
        return result
