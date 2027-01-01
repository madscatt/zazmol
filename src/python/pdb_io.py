


#from __future__ import unicode_literals
#
'''
    SASMOL: Copyright (C) 2011 Joseph E. Curtis, Ph.D. 

    This program is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this program.  If not, see <http://www.gnu.org/licenses/>.
'''
import string
import locale
import numpy
import io
import logging

from . import config as config

#	PDB_IO
#
#	12/5/2009	--	initial coding			                        :	jc
#	12/10/2009	--	doc strings 			                        :	jc
#	01/01/2011	--	added dcdio wrappers		                    :	jc
#	08/26/2016	--	forked from file_io                             :	jc
#
#LC	 1         2         3         4         5         6         7
#LC4567890123456789012345678901234567890123456789012345678901234567890123456789
#								       *      **
'''
	PDB_IO is the main module that contains classes that 
	read and write protein data bank files from and to the hard disk,

	The methods (read_pdb, write_pdb) are used to read and write data
	using the PDB file format as described at the following
	web-site:

	http://deposit.rcsb.org/adit/docs/pdb_atom_format.html

    These classes are accessed by the Atom class found in
    the sasmol.system module through the file_io File() class.
'''


class PDBElementResolutionError(ValueError):
    '''Raised when a PDB atom name cannot be mapped to an element.'''

class PDB(object):
    '''
    Methods for reading, writing, and validating PDB-formatted molecular data.

    Examples
    --------
    >>> import sasmol.system as system
    >>> molecule = system.Molecule(filename='input.pdb')
    >>> molecule.write_pdb('output.pdb', 0, 'w')
    '''

    def _pdb_optional_field_value(self, field_name, atom_index, default_value, fill_missing_optional):
        if not fill_missing_optional:
            return getattr(self, field_name)[atom_index]

        try:
            return getattr(self, field_name)[atom_index]
        except (AttributeError, IndexError, TypeError):
            return default_value

    def _empty_biomt_record(self):
        return {
            'subdivs': [],
            'auth_bio_unit': '',
            'soft_bio_unit': '',
            'rot': [],
            'trans': [],
        }

    def _parse_biomt_header_records(self, header_lines):
        """
        Parse BIOMT metadata from REMARK 350 header lines.

        This parser is intentionally passive: it records metadata only and
        does not alter coordinates or apply transforms.
        """
        biomt = {}

        current_biomol_no = None
        current_transform_id = None
        current_rot = None
        current_trans = None
        next_row = 1

        for line in header_lines:
            if not line.startswith('REMARK 350'):
                continue

            text = line[10:].strip()
            if not text:
                continue

            if text.startswith('BIOMOLECULE:'):
                current_biomol_no = None
                current_transform_id = None
                current_rot = None
                current_trans = None
                next_row = 1

                if ':' not in text:
                    continue

                biomol_txt = text.split(':', 1)[1]
                for token in biomol_txt.split(','):
                    token = token.strip()
                    if token:
                        try:
                            current_biomol_no = int(token)
                            break
                        except Exception:
                            continue

                if current_biomol_no is not None and current_biomol_no not in biomt:
                    biomt[current_biomol_no] = self._empty_biomt_record()
                continue

            if current_biomol_no is None:
                continue

            record = biomt[current_biomol_no]

            if text.startswith('AUTHOR DETERMINED BIOLOGICAL UNIT:'):
                if ':' in text:
                    record['auth_bio_unit'] = text.split(':', 1)[1].strip()
                continue

            if text.startswith('SOFTWARE DETERMINED'):
                if ':' in text:
                    record['soft_bio_unit'] = text.split(':', 1)[1].strip()
                continue

            if text.startswith('APPLY THE FOLLOWING TO CHAINS:') or text.startswith('AND CHAINS:'):
                if ':' in text:
                    chains_txt = text.split(':', 1)[1]
                    for chain in chains_txt.split(','):
                        chain = chain.strip()
                        if chain and chain not in record['subdivs']:
                            record['subdivs'].append(chain)
                continue

            if not text.startswith('BIOMT'):
                continue

            cols = text.split()
            if len(cols) < 6:
                continue

            row_token = cols[0]
            if len(row_token) < 6:
                continue

            try:
                row_num = int(row_token[-1])
            except Exception:
                continue

            if row_num not in [1, 2, 3]:
                continue

            try:
                transform_id = int(cols[1])
                rot_values = [float(cols[2]), float(cols[3]), float(cols[4])]
                trans_value = float(cols[5])
            except Exception:
                continue

            if row_num == 1:
                current_transform_id = transform_id
                current_rot = numpy.zeros((3, 3), config.CALC_DTYPE)
                current_trans = numpy.zeros(3, config.CALC_DTYPE)
                next_row = 1

            if current_transform_id is None:
                continue

            if transform_id != current_transform_id:
                if row_num != 1:
                    continue
                current_transform_id = transform_id
                current_rot = numpy.zeros((3, 3), config.CALC_DTYPE)
                current_trans = numpy.zeros(3, config.CALC_DTYPE)
                next_row = 1

            if row_num != next_row:
                if row_num != 1:
                    continue
                current_transform_id = transform_id
                current_rot = numpy.zeros((3, 3), config.CALC_DTYPE)
                current_trans = numpy.zeros(3, config.CALC_DTYPE)
                next_row = 1

            current_rot[row_num - 1] = numpy.array(rot_values, config.CALC_DTYPE)
            current_trans[row_num - 1] = trans_value

            if row_num == 3:
                record['rot'].append(current_rot.copy())
                record['trans'].append(current_trans.copy())
                current_transform_id = None
                current_rot = None
                current_trans = None
                next_row = 1
            else:
                next_row = row_num + 1

        return biomt

    def print_error(self,name,my_message):
        '''
        Build a formatted error message list for element-name parsing failures.

        Parameters
        ----------
        name
            string : atom name that failed element resolution

        my_message
            string : descriptive error details

        Returns
        -------
        list
            list containing one formatted error message string
        '''

        error = []
        message = '\nELEMENT NAME NOT IN CHARMM DATABASE AND SINGLE CHARACTER OPTION NOT APPLICABLE\n'
        message += '\n'+name+'\n'
        message +=  my_message+'\n'
        message += ' stopping now: name = '+name+'\n'
        error.append(message)

        return error

    def check_error(self,error):
        '''
        Raise an exception when an error list is non-empty.

        Parameters
        ----------
        error
            list : messages returned by validation helpers
        '''

        if(len(error)>0):
            raise PDBElementResolutionError('\n'.join(error))

        return

    def _parse_pdb_id_field(self, field, pdb_id_mode='standard',
                            ambiguous_vmd_hex='error',
                            overflow_threshold=None,
                            previous_value=None,
                            ordinal=None,
                            label='PDB id'):
        '''
        Parse decimal PDB identifiers, with opt-in support for VMD hex overflow.
        '''

        if pdb_id_mode == 'standard':
            return locale.atoi(field)

        if pdb_id_mode != 'vmd_hex':
            raise ValueError('unsupported pdb_id_mode: ' + str(pdb_id_mode))

        if ambiguous_vmd_hex not in ('error', 'hex'):
            raise ValueError(
                'unsupported ambiguous_vmd_hex: ' + str(ambiguous_vmd_hex))

        raw = field.strip()
        if raw == '':
            raise ValueError('empty ' + label)

        hexdigits = '0123456789abcdefABCDEF'
        if any(character not in hexdigits for character in raw):
            raise ValueError('invalid VMD hex ' + label + ': ' + field)

        hex_value = int(raw, 16)
        has_hex_letter = any(character in 'abcdefABCDEF' for character in raw)
        if has_hex_letter:
            return hex_value

        decimal_value = locale.atoi(field)
        if overflow_threshold is None or hex_value <= overflow_threshold:
            return decimal_value
        if decimal_value == overflow_threshold:
            return decimal_value

        if previous_value is not None:
            if previous_value >= overflow_threshold:
                return hex_value
            if decimal_value >= previous_value:
                return decimal_value

        if ordinal is not None and ordinal > overflow_threshold:
            return hex_value

        if ambiguous_vmd_hex == 'hex':
            return hex_value

        raise ValueError(
            'ambiguous numeric VMD hex ' + label + ': ' + field)

    def _read_pdb_id_options(self, kwargs):
        '''
        Normalize read_pdb identifier parsing options.
        '''

        pdb_id_mode = kwargs.get('pdb_id_mode', 'standard')
        ambiguous_vmd_hex = kwargs.get('ambiguous_vmd_hex', 'error')

        return pdb_id_mode, ambiguous_vmd_hex

    def element_filter(self):
        '''	
        This function filters the PDB file to sraighten
        out various things (add to this as you go along).
        
        Filter element list... 
        '''
        unique_elements = []
        error = []
        single_atom_names = ['H','F','B','D','C','N','O','S','P','I','K','U','V','W','Y']

        for i in range(len(self._name)):
            name = self._name[i].upper()
            resname = self._resname[i].upper()
            if (self._element[i]=='' or self._element[i]==' ' or self._element[i]=='  '):
                natoms = len(self._name[i])
                error,self._element[i] = self.get_element(name,resname)
                self.check_error(error)

            if(self._element[i] not in unique_elements): 
                unique_elements.append(self._element[i])

        return unique_elements

    def get_element(self,name,resname):
        '''
        Get elment from charmm27 atom name list plus extras from periodic table
        and resolve name conflicts	
        '''

        error = []
        element_name = ''
	
        #hydrogen,carbon,nitrogen,oxygen,sulfur,phosphorus,other = self.charmm_names()	
        charmm_names = self.charmm_names()
        hydrogen = charmm_names['hydrogen']
        carbon = charmm_names['carbon']
        nitrogen = charmm_names['nitrogen']
        oxygen = charmm_names['oxygen']
        sulfur = charmm_names['sulfur']
        phosphorus = charmm_names['phosphorus']
        other = charmm_names['other']

        conflict_atoms = ['CD','CE','HE','HG','NE','ND','NB','PB','PA']
	
        if(name in conflict_atoms and (name == resname)):
            element_name = name	
        elif(name in hydrogen): element_name = 'H'
        elif(name in carbon): element_name = 'C'
        elif(name in nitrogen): element_name = 'N'
        elif(name in oxygen): element_name = 'O'
        elif(name in sulfur): element_name = 'S'
        elif(name in phosphorus): element_name = 'P'
        elif(name == '1H'): element_name = name
        elif(name == '2H'): element_name = "D"
        elif(name == "SOD"): element_name = 'NA'
        elif(name == "POT"): element_name = 'K'
        elif(name == "CAL"): element_name = 'CA'
        elif(name == "CLA"): element_name = 'CL'
        elif(name == "CES"): element_name = 'CS'
        elif(name == "F2'"): element_name = 'F'
        elif(name in other): element_name = name
        elif(len(name)>0):
            if(name[0].isalpha()):
                element_name = name[0]
            elif(name[0].isdigit() and len(name)>1):
                if(name[1].isalpha()):
                    element_name = name[1]
                else:
                    my_message = '\nFIRST AND SECOND CHARACTER IN ATOM NAME CAN NOT BE A NUMBER\n'
                    error = self.print_error(name,my_message)
            else:
                my_message = '\nFIRST CHARACTER IN ATOM NAME CAN NOT BE A NUMBER\n'
                error = self.print_error(name,my_message)
        else:
            my_message = '\nNO CHARACTERS FOUND FOR ATOM NAME\n'
            error = self.print_error(name,my_message)
	
        return error,element_name

    def write_pdb(self,filename,frame,flag,**kwargs):

        '''
        Write one coordinate frame to a PDB file.

        Parameters
        ----------
        filename
            string : output PDB filename

        frame
            integer : frame index in ``self._coor`` to write

        flag
            string : file mode, usually ``'w'`` or ``'a'``

        kwargs
            optional keyword arguments:
            ``model`` (MODEL record number),
            ``final`` (write terminal END),
            ``conect`` (include CONECT records),
            ``fill_missing_optional`` (fill missing optional PDB fields)

        Returns
        -------
        int
            1 when write path completes

        Examples
        --------
        >>> import sasmol.system as system
        >>> molecule = system.Molecule(filename='input.pdb')
        >>> molecule.write_pdb('single_frame.pdb', 0, 'w')
        >>> molecule.write_pdb('trajectory_models.pdb', 0, 'w', model=1)
        '''

        debug=0
        result=1
        conect = False
        fill_missing_optional = kwargs.get('fill_missing_optional', False)
        logger = logging.getLogger(__name__)
	
        if(flag=='w' or flag=='W'):
            infile=open(filename,'w')
        elif(flag=='a' or flag=='A'):				
            infile=open(filename,'a')
	
        if 'conect' in kwargs:
            conect = kwargs['conect']
		
        if 'model' in kwargs:
            this_frame = kwargs['model']
            infile.write("MODEL "+str(this_frame)+"\n")

        if(debug==1):
            infile.write("          1         2         3         4         5         6         7         \n")
            infile.write("01234567890123456789012345678901234567890123456789012345678901234567890123456789\n")

        for i in range(len(self._atom)):
			
            this_index = self._index[i]
	
            this_resid = self._resid[i]

            if(this_index > 99999):
                this_index = '99999'
            elif(this_index < -9999):
                this_index = '-9999'
            else:
                this_index = str(this_index)

            if(this_resid > 9999):
                this_resid = '9999'
            elif(this_resid < -999):
                this_resid = '-999'

            try:
                sx = "{0:8.3f}".format(float(self._coor[frame,i,0]))[:8]
                sy = "{0:8.3f}".format(float(self._coor[frame,i,1]))[:8]
                sz = "{0:8.3f}".format(float(self._coor[frame,i,2]))[:8]

                loc = self._pdb_optional_field_value('_loc',i,' ',fill_missing_optional)
                rescode = self._pdb_optional_field_value('_rescode',i,' ',fill_missing_optional)
                occupancy = self._pdb_optional_field_value('_occupancy',i,'0.00',fill_missing_optional)
                beta = self._pdb_optional_field_value('_beta',i,'0.00',fill_missing_optional)
                segname = self._pdb_optional_field_value('_segname',i,' ',fill_missing_optional)
                element = self._pdb_optional_field_value('_element',i,' ',fill_missing_optional)
                charge = self._pdb_optional_field_value('_charge',i,' ',fill_missing_optional)

                infile.write("%-6s%5s %-4s%1s%-4s%1s%4s%1s   %8s%8s%8s%6s%6s      %-4s%2s%2s\n" % (self._atom[i],this_index,self._name[i],loc,self._resname[i],self._chain[i],this_resid,rescode,sx,sy,sz,occupancy,beta,segname,element,charge))
            except Exception:
                if config.__logging_level__ == 'DEBUG':
                    logger.debug('Unexpected error writing PDB atom index %s', i, exc_info=True)
                if fill_missing_optional:
                    infile.close()
                    raise

        if ('final' in kwargs) or ('model' not in kwargs):

            if conect:
                conect_lines = self.create_conect_pdb_lines()
                for line in conect_lines:
                    infile.write(line + '\n')

            infile.write("END\n")

        else:

            infile.write("ENDMDL\n")

        # if 'model' in kwargs:
        #     infile.write("ENDMDL\n")
        # else:
        #     if conect:
        #         conect_lines = self.create_conect_pdb_lines()
        #         for line in conect_lines:
        #             infile.write(line + '\n')
        #
        #     infile.write("END\n")
        #
        # if 'final' in kwargs:
        #     infile.write("END\n")

        infile.close()
    
        return result

    def get_resnames(self):
        '''
        This method holds names of residues to use to set moltype.  Based on Charmm 27 naming.
        '''

        protein_resnames=['ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','HSD','HSE','HSP','ILE','LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL']
	
        # These historical return values are retained for callers.  Nucleic
        # identity is defined by ``nucleic_evidence_registry`` below, rather
        # than by the order of these lists.
        dna_resnames=['NUSA','NUSG','NUSC','NUSU','DA','DG','DC','DT','DI','DU']

        rna_resnames=['RNUS','RNUA','RUUG','RNUC']

        nucleic_resnames = ['GUA','ADE','CYT','THY','URA','G', 'A', 'C', 'T', 'U',
                            'DA','DG','DC','DT','DI','DU',
                            'NUSA','NUSG','NUSC','NUSU',
                            'RNUS','RNUA','RUUG','RNUC']

        water_resnames=['TIP3','SPCE','TIP','SPC','TIP4','TP3M'] 
			
        return protein_resnames,dna_resnames,rna_resnames,nucleic_resnames,water_resnames

    def moltype_for_resname(self, resname):
        '''
        Return an initial descriptor-only moltype.

        The authoritative DNA/RNA decision is made later by
        :meth:`classify_nucleic_moltypes`, from residue atom evidence and
        effective-group aggregation.  A recognized but sugar-unspecified
        nucleic residue is deliberately initialized as ``nucleic``.
        '''

        protein_resnames,dna_resnames,rna_resnames,nucleic_resnames,water_resnames = self.get_resnames()
        registry = self.nucleic_evidence_registry()

        if resname in protein_resnames:
            return 'protein'
        if resname in registry['explicit_ribonucleotide']:
            return 'rna'
        if resname in registry['explicit_deoxy']:
            return 'dna'
        if resname in registry['recognized_nucleic']:
            return 'nucleic'
        if resname in water_resnames:
            return 'water'
        return 'other'

    def nucleic_rna_atom_aliases(self):
        '''
        Atom names accepted as ribose 2'-oxygen evidence for RNA.
        '''

        return ["O2'", "O2*"]

    def nucleic_evidence_registry(self):
        '''Return mutually exclusive, coordinate-only nucleic name evidence.

        Bare base and legacy base names intentionally carry no sugar identity.
        Names are listed explicitly: this method must never infer a class from
        a prefix such as ``D`` or ``R``.
        '''

        explicit_deoxy = ('DA', 'DC', 'DG', 'DT', 'DI', 'DU',
                           'NUSA', 'NUSG', 'NUSC', 'NUSU')
        explicit_ribonucleotide = ('RNUS', 'RNUA', 'RUUG', 'RNUC')
        sugar_dependent_ambiguous = ('A', 'C', 'G', 'T', 'U',
                                     'ADE', 'CYT', 'GUA', 'THY', 'URA')
        recognized_unspecified = ()
        recognized_nucleic = set(explicit_deoxy)
        recognized_nucleic.update(explicit_ribonucleotide)
        recognized_nucleic.update(sugar_dependent_ambiguous)
        recognized_nucleic.update(recognized_unspecified)
        return {
            'explicit_deoxy': set(explicit_deoxy),
            'explicit_ribonucleotide': set(explicit_ribonucleotide),
            'sugar_dependent_ambiguous': set(sugar_dependent_ambiguous),
            'recognized_unspecified': set(recognized_unspecified),
            'recognized_nucleic': recognized_nucleic,
        }

    def nucleic_sugar_atom_aliases(self):
        '''Return exact accepted aliases for the ribose/deoxyribose ring.'''

        return {
            'C1': ("C1'", 'C1*'),
            'C2': ("C2'", 'C2*'),
            'C3': ("C3'", 'C3*'),
            'C4': ("C4'", 'C4*'),
            'O4': ("O4'", 'O4*'),
        }

    def _normalize_nucleic_atom_name(self, atom_name):
        '''Normalize fixed-field padding without changing chemical punctuation.'''

        return '' if atom_name is None else str(atom_name).strip()

    def _unique_values(self, values):
        unique_values = []
        for value in values:
            if value not in unique_values:
                unique_values.append(value)
        return unique_values

    def _effective_moltype_group(self, segname, chain):
        '''
        Return the segment-like grouping used for nucleic moltype inference.

        PDBScan mode intentionally preserves blank PDB segnames so downstream
        scanners can segment later.  For read-time nucleic inference, a blank
        segname falls back to chain; if both are blank there is no defensible
        segment-wide group.
        '''

        this_segname = '' if segname is None else str(segname).strip()
        this_chain = '' if chain is None else str(chain).strip()

        if this_segname:
            return ('segname', this_segname, this_segname)
        if this_chain:
            return ('chain', this_chain, 'chain:%s' % this_chain)
        return ('none', '', '')

    def _nucleic_descriptor_values(self, name):
        try:
            return list(getattr(self, name)())
        except Exception:
            return []

    def _analyze_nucleic_moltypes(self):
        '''Analyze coordinate-only nucleic evidence without mutating the molecule.'''

        names = self._nucleic_descriptor_values('name')
        resnames = self._nucleic_descriptor_values('resname')
        segnames = self._nucleic_descriptor_values('segname')
        chains = self._nucleic_descriptor_values('chain')
        resids = self._nucleic_descriptor_values('resid')
        rescodes = self._nucleic_descriptor_values('rescode')
        records = self._nucleic_descriptor_values('atom')
        moltypes = self._nucleic_descriptor_values('moltype')
        natoms = max(len(names), len(resnames), len(segnames), len(chains),
                     len(resids), len(rescodes), len(records), len(moltypes))
        registry = self.nucleic_evidence_registry()
        rna_aliases = set(self.nucleic_rna_atom_aliases())
        sugar_aliases = {key: set(value) for key, value in
                         self.nucleic_sugar_atom_aliases().items()}

        def value(values, index, default=''):
            return values[index] if index < len(values) else default

        # Preserve all non-nucleic assignments.  Proposed nucleic assignments
        # below are derived only from descriptors, never from this value.
        proposed = list(moltypes)
        if len(proposed) < natoms:
            proposed.extend([''] * (natoms - len(proposed)))

        residues = []
        current = None
        occurrence = 0
        for index in range(natoms):
            resname = str(value(resnames, index, '')).strip()
            if resname not in registry['recognized_nucleic']:
                current = None
                continue
            signature = (str(value(segnames, index, '')).strip(),
                         str(value(chains, index, '')).strip(),
                         value(resids, index, ''),
                         str(value(rescodes, index, '')).strip(), resname)
            if current is None or current['signature'] != signature:
                occurrence += 1
                current = {'signature': signature, 'occurrence': occurrence,
                           'indices': [], 'atom_names': set(), 'records': set()}
                residues.append(current)
            current['indices'].append(index)
            current['atom_names'].add(self._normalize_nucleic_atom_name(value(names, index, '')))
            record = str(value(records, index, '')).strip()
            if record:
                current['records'].add(record)

        for residue in residues:
            segname, chain, resid, rescode, resname = residue['signature']
            atoms = residue['atom_names']
            has_o2prime = sorted(atoms.intersection(rna_aliases))
            complete_deoxy = (not has_o2prime and
                               all(atoms.intersection(sugar_aliases[position])
                                   for position in ('C1', 'C2', 'C3', 'C4', 'O4')))
            explicit_dna = resname in registry['explicit_deoxy']
            explicit_rna = resname in registry['explicit_ribonucleotide']
            conflict_reasons = []
            if explicit_dna and has_o2prime:
                conflict_reasons.append('explicit deoxy name with O2prime evidence')
            if explicit_rna and complete_deoxy:
                conflict_reasons.append('explicit ribonucleotide name with complete deoxy sugar')
            if conflict_reasons:
                identity = 'conflict'
                evidence = 'conflict'
            elif has_o2prime:
                identity = 'rna'
                evidence = 'o2prime'
            elif explicit_dna:
                identity = 'dna'
                evidence = 'explicit_deoxy_name'
            elif complete_deoxy:
                identity = 'dna'
                evidence = 'complete_deoxy_sugar'
            elif explicit_rna:
                identity = 'rna'
                evidence = 'explicit_ribonucleotide_name'
            else:
                identity = 'ambiguous'
                evidence = 'insufficient_coordinate_evidence'
            residue.update({'segname': segname, 'chain': chain, 'resid': resid,
                            'rescode': rescode, 'resname': resname,
                            'identity': identity, 'evidence': evidence,
                            'o2prime_atoms': has_o2prime,
                            'complete_deoxy_sugar': complete_deoxy,
                            'conflict_reasons': conflict_reasons})

        groups = {}
        for residue in residues:
            source, group_value, group_key = self._effective_moltype_group(
                residue['segname'], residue['chain'])
            if source == 'none':
                group_key = 'unassigned:%d' % residue['occurrence']
            group = groups.setdefault(group_key, {
                'grouping_source': source, 'grouping_value': group_value,
                'segname': residue['segname'], 'chains': [], 'residues': []})
            if residue['chain'] not in group['chains']:
                group['chains'].append(residue['chain'])
            group['residues'].append(residue)

        report = {'overall_status': 'clean', 'segments': {}, 'messages': []}
        status_priority = {'clean': 0, 'ambiguous': 1, 'conflict': 2}
        overall = 'clean'
        for group_key, group in groups.items():
            identities = [residue['identity'] for residue in group['residues']]
            has_dna = 'dna' in identities
            has_rna = 'rna' in identities
            has_conflict = 'conflict' in identities
            if has_conflict or (has_dna and has_rna):
                identity, canonical = 'conflict', 'nucleic'
            elif has_dna:
                identity, canonical = 'resolved_dna', 'dna'
            elif has_rna:
                identity, canonical = 'resolved_rna', 'rna'
            else:
                identity, canonical = 'ambiguous', 'nucleic'
            if group['grouping_source'] == 'none':
                # Both identifiers are blank: this group represents exactly one
                # residue and must not propagate evidence to another residue.
                local = group['residues'][0]['identity']
                identity = {'dna': 'resolved_dna', 'rna': 'resolved_rna',
                            'ambiguous': 'ambiguous', 'conflict': 'conflict'}[local]
                canonical = {'dna': 'dna', 'rna': 'rna',
                             'ambiguous': 'nucleic', 'conflict': 'nucleic'}[local]
            for residue in group['residues']:
                for index in residue['indices']:
                    proposed[index] = canonical
            o2_evidence = []
            deoxy_names = []
            ribo_names = []
            ambiguous_names = []
            conflict_residues = []
            record_classes = []
            residue_decisions = []
            for residue in group['residues']:
                if residue['resname'] in registry['explicit_deoxy'] and residue['resname'] not in deoxy_names:
                    deoxy_names.append(residue['resname'])
                if residue['resname'] in registry['explicit_ribonucleotide'] and residue['resname'] not in ribo_names:
                    ribo_names.append(residue['resname'])
                if residue['identity'] == 'ambiguous' and residue['resname'] not in ambiguous_names:
                    ambiguous_names.append(residue['resname'])
                for atom_name in residue['o2prime_atoms']:
                    if atom_name not in o2_evidence:
                        o2_evidence.append(atom_name)
                for record in sorted(residue['records']):
                    if record not in record_classes:
                        record_classes.append(record)
                decision = {'resname': residue['resname'], 'resid': residue['resid'],
                            'rescode': residue['rescode'], 'chain': residue['chain'],
                            'identity': residue['identity'], 'evidence': residue['evidence'],
                            'o2prime_atoms': list(residue['o2prime_atoms']),
                            'complete_deoxy_sugar': residue['complete_deoxy_sugar'],
                            'conflict_reasons': list(residue['conflict_reasons'])}
                residue_decisions.append(decision)
                if residue['identity'] == 'conflict':
                    conflict_residues.append(decision)
            message = ''
            if identity == 'conflict':
                message = 'conflicting DNA and RNA coordinate evidence'
            elif identity == 'ambiguous':
                message = 'insufficient coordinate evidence to resolve DNA or RNA'
            segment = {
                'grouping_source': group['grouping_source'],
                'grouping_value': group['grouping_value'],
                'segname': group['segname'], 'chain': group['chains'][0] if group['chains'] else '',
                'chains': list(group['chains']), 'identity': identity,
                'canonical_moltype': canonical, 'status': identity,
                'assigned_moltypes': [canonical],
                'atom_count': sum(len(residue['indices']) for residue in group['residues']),
                'residue_count': len(group['residues']),
                'residue_decisions': residue_decisions,
                'dna_resname_evidence': deoxy_names,
                'rna_resname_evidence': ribo_names,
                'ambiguous_resnames': ambiguous_names,
                'rna_atom_evidence': o2_evidence,
                'complete_deoxy_sugar_evidence': [decision['resname'] for decision in residue_decisions if decision['complete_deoxy_sugar']],
                'conflicting_residues': conflict_residues,
                'record_classes': record_classes,
                'decision': 'assigned recognized nucleic atoms as %s' % canonical,
                'evidence': [message] if message else []}
            report['segments'][group_key] = segment
            if message:
                report['messages'].append('Segment %s: %s.' % (group_key, message))
            group_status = 'conflict' if identity == 'conflict' else ('ambiguous' if identity == 'ambiguous' else 'clean')
            if status_priority[group_status] > status_priority[overall]:
                overall = group_status
        report['overall_status'] = overall
        return proposed, report

    def classify_nucleic_moltypes(self):
        '''Apply the authoritative coordinate-only nucleic classification.'''

        proposed, report = self._analyze_nucleic_moltypes()
        self._moltype = proposed
        self._moltypes = self._unique_values(proposed)
        self._number_of_moltypes = len(self._moltypes)
        return report

    def moltype_by_segname_report(self):
        '''
        Build a non-mutating report of moltype assignments by segment.

        The report does not alter ``moltype`` values assigned by ``read_pdb``.
        It is intended for callers that need to understand when nucleic-acid
        residue names are DNA/RNA-ambiguous or when a segment contains mixed
        assigned moltypes.

        Returns
        -------
        dict
            report with ``overall_status``, ``segments``, and ``messages``.
        '''

        # Keep report generation non-mutating while sharing every decision with
        # ``classify_nucleic_moltypes``.
        return self._analyze_nucleic_moltypes()[1]

    def initialize_children(self):

        '''
            This initializes the following "children" with their
            masks already defined to the "parent" molecule

            names() 		: names_mask()
            resnames()		: resnames_mask()
            resids()		: resids_mask()
            chains()		: chains_mask()
            segnames()		: segnames_mask()
            occupancies()	: occupancies_mask()
            betas()		: betas_mask()
            elements()		: elements_mask()
			
            The objects on the left contain the unique values and
            the objects on the right contain the masks that have
            the indices to extract the information for each unique
            value from the parent molecule.

        '''

        number_of_names = self.number_of_names() ; unique_names = self.names()
        number_of_resnames = self.number_of_resnames() ; unique_resnames = self.resnames()
        number_of_resids = self.number_of_resids() ; unique_resids = self.resids()
        number_of_chains = self.number_of_chains() ; unique_chains = self.chains()
        number_of_occupancies = self.number_of_occupancies() ; unique_occupancies = self.occupancies()
        number_of_betas = self.number_of_betas() ; unique_betas = self.betas()
        number_of_elements = self.number_of_elements() ; unique_elements = self.elements()
        number_of_segnames = self.number_of_segnames() ; unique_segnames = self.segnames()
        natoms = self.natoms()
        name = self.name() ; resname = self.resname() ; resid = self.resid() ; chain = self.chain()
        occupancy = self.occupancy() ; beta = self.beta() ; element = self.element() ; segname = self.segname()

        names = [] ; resnames = [] ; resids = [] ; chains = [] 
        occupancies = [] ; betas = [] ; elements = [] ; segments = []

        names_mask = numpy.zeros((number_of_names,natoms),int)
        resnames_mask = numpy.zeros((number_of_resnames,natoms),int)
        resids_mask = numpy.zeros((number_of_resids,natoms),int)
        chains_mask = numpy.zeros((number_of_chains,natoms),int)
        occupancies_mask = numpy.zeros((number_of_occupancies,natoms),int)
        betas_mask = numpy.zeros((number_of_betas,natoms),int)
        elements_mask = numpy.zeros((number_of_elements,natoms),int)
        segnames_mask = numpy.zeros((number_of_segnames,natoms),int)

        nresid = 0

        for i in range(natoms):

            names_mask[unique_names.index(name[i])][i] = 1
            resnames_mask[unique_resnames.index(resname[i])][i] = 1
            resids_mask[unique_resids.index(resid[i])][i] = 1
            chains_mask[unique_chains.index(chain[i])][i] = 1
            occupancies_mask[unique_occupancies.index(occupancy[i])][i] = 1
            betas_mask[unique_betas.index(beta[i])][i] = 1
            elements_mask[unique_elements.index(element[i])][i] = 1
            segnames_mask[unique_segnames.index(segname[i])][i] = 1

        self._names_mask = names_mask
        self._resnames_mask = resnames_mask
        self._resids_mask = resids_mask
        self._chains_mask = chains_mask
        self._occupancies_mask = occupancies_mask
        self._betas_mask = betas_mask
        self._elements_mask = elements_mask
        self._segnames_mask = segnames_mask

        return


    def check_for_all_zero_columns(self, coor, frame=0):
        '''
            Make sure there are no two all zero columns in coordinates
            This is needed for the alignment module 
        '''
        SMALL = 1.0E-10
        x0,y0,z0=False,False,False
        if sum(coor[frame][:,0]**2)<SMALL:
            x0=True
        if sum(coor[frame][:,1]**2)<SMALL:
            y0=True
        if sum(coor[frame][:,2]**2)<SMALL:
            z0=True
        if x0:
            coor[frame][0][0]=SMALL
        if y0:
            coor[frame][0][1]=SMALL
        if z0:
            coor[frame][0][2]=SMALL

        return

    _PDB_ATOM_IDENTITY_FIELDS = (
        'atom name', 'alternate location', 'residue name', 'chain', 'residue id',
        'insertion code', 'segment name')

    def _pdb_atom_identity(self, lin):
        '''
        Fields that identify the atom on an ATOM/HETATM line. The atom serial
        is left out because it may be renumbered or overflowed (*****).
        '''
        line = lin.rstrip('\r\n').ljust(80)
        return (line[12:16].strip(), line[16].strip(), line[17:21].strip(),
                line[21].strip(), line[22:26].strip(), line[26].strip(),
                line[72:76].strip())

    def read_pdb(self,filename,**kwargs):
        '''
        Read a PDB file and populate molecule descriptors.

        Parameters
        ----------
        filename
            string : input PDB filename

        kwargs
            optional keyword arguments:
            ``verbose`` (print read progress),
            ``fastread`` (skip heavier checks),
            ``pdbscan`` (scan mode used by callers)

        Exact ``*****`` atom serials are unavailable source identifiers. Their
        ``original_index`` entries use one-based atom positions; ``index`` is
        unchanged. Substituted positions must not collide with real serials
        or resolve CONECT endpoints. Residue IDs and other malformed fields
        retain their existing parsing rules.

        Every later model or frame must list the same atoms in the same order
        as the first: atom name, alternate location, residue name, chain,
        residue id and insertion code are compared row by row (segment name
        too, when both rows carry one). A mismatch raises a ``ValueError``
        that names the model and row.

        Returns
        -------
        int
            1 when read path completes

        Examples
        --------
        >>> import sasmol.system as system
        >>> molecule = system.Molecule()
        >>> molecule.read_pdb('input.pdb')
        >>> molecule.natoms() > 0
        True
        '''
        self._mmcif_metadata = None
        debug=0
        result=1

        protein_resnames,dna_resnames,rna_resnames,nucleic_resnames,water_resnames = self.get_resnames()

        ### LONG	Need to properly import header information
	
        # see: http://deposit.rcsb.org/adit/docs/pdb_atom_format.html

        fastread = False
        pdbscan = False
        printme = True
        printme = False

        if 'verbose' in kwargs:
            printme = kwargs['verbose']
			
        if 'fastread' in kwargs:
            fastread = kwargs['fastread']
            if(fastread):
                printme = False

        if 'pdbscan' in kwargs:
            pdbscan = kwargs['pdbscan']

        pdb_id_mode, ambiguous_vmd_hex = self._read_pdb_id_options(kwargs)
	
        with io.open(filename, 'r') as temp_infile:
            infile = temp_infile.readlines()

        if(printme): print('reading filename: ',filename)
		
        atom=[] ; index=[] ; original_index=[] ; name=[] ; loc=[] ; resname=[] ; chain=[] ; resid=[] ; rescode=[]
        x=[] ; y=[] ; z=[] 
        occupancy=[] ; beta=[] ; segname=[] ; element=[] ; charge=[] ; moltype=[] ; conect = {}
        residue_flag = [] ; original_resid=[] ; header = []
	
        # first check to see how many frames are in the file

        num_model = 0
        num_endmdl = 0
        num_end = 0
        
        num_frames = 1
        
        count_index = 0

        num_counts_this_model = 0 # number of atoms encompassed by "MODEL" and "ENDMDL" lines
        num_counts_this_end = 0 # number of atoms before the first "END" line or between two consecutive "END" lines
        num_counts_per_model = [] # array of number of atoms encompassed by "MODEL" and "ENDMDL" lines
        num_counts_per_end = [] # array of number of atoms before the first "END" line or between two consecutive "END" lines
        modelON = False # Flag to indicate that a "MODEL" frame is being read
        for i in range(len(infile)):
            lin=infile[i]
            #lins=string.split(infile[i])
            lins=infile[i].split()
            if (len(lins)==0):
                if ((i+1)==len(infile)):
                    lins=['']
                    if modelON:
                        raise Exception('There should be an ENDMDL pairing with MODEL')
                    else:
                        continue

            #record_name = string.strip(lin[0:6])
            record_name = lin[0:6].strip()
            # PDB inputs in SASSIE workflows are intentionally broad. This
            # pre-scan ignores non-coordinate records while preserving strict
            # checks for malformed MODEL/ENDMDL frame structure below.
            try:
                if(lins[0]=='MODEL'):
                    if modelON:
                        raise Exception('Encountered two consecutive MODEL lines') 
                    if (num_counts_this_model != 0):
                        raise Exception('There should not be atoms after ENDMDL and before MODEL lines')
                    modelON = True
                elif(lins[0]=='ENDMDL'):
                    if not modelON:
                        raise Exception('Encountered two consecutive ENDMDL lines')
                    modelON = False
                    num_counts_per_model.append(num_counts_this_model)
                    num_counts_this_model = 0
                elif(lins[0]=='END'):
                    num_counts_per_end.append(num_counts_this_end)
                    num_counts_this_end = 0
            except Exception:
                pass
			#
            if((record_name == 'ATOM' or record_name == 'HETATM')):
                count_index += 1
                num_counts_this_model += 1
                num_counts_this_end += 1
		#
		#

        if ( (len(num_counts_per_end)==0) and (len(num_counts_per_model)!=0) ):
            raise Exception('According to Protein Data Bank Contents Guide, END line must appear in each coor entry')
        if (len(num_counts_per_model)!=0 and (len(num_counts_per_end)>1 or sum(num_counts_per_model)!=sum(num_counts_per_end))):
            if(printme): print(num_counts_per_model,num_counts_per_end)
            raise Exception('Only one terminating END line is allowed for pdb entries with multiple MODEL')
		#
        if (len(num_counts_per_model)>0):
            num_frames = len(num_counts_per_model)
            num_atoms = num_counts_per_model[0]
            if not all(x == num_atoms for x in num_counts_per_model):
                raise Exception('number of atoms per frame is not equal')
        elif (len(num_counts_per_end)>0):
            num_frames = len(num_counts_per_end)
            num_atoms = num_counts_per_end[0]
            if not all(x == num_atoms for x in num_counts_per_end):
                raise Exception('number of atoms per frame is not equal')
        elif ( (len(num_counts_per_model)==0) and (len(num_counts_per_end)==0) ):
            num_frames = 1
            num_atoms = num_counts_this_model
        else:
            raise Exception('unexpected error!')

        if(printme): print('num_atoms = ',num_atoms)

        if(printme): print('>>> found ',num_frames,' model(s) or frame(s)')			
        this_frame = 1		

        true_index = 0
	
        coor=numpy.zeros((num_frames,num_atoms,3),config.COORD_DTYPE)

        unique_names = [] ; unique_resnames = [] ; unique_resids = [] ; unique_chains = [] 
        unique_occupancies = [] ; unique_betas = [] ; unique_segnames = [] ; unique_moltypes = []
        previous_resid = None
        substituted_serials = set()
        first_frame_identity = [] # atom identity of each ATOM/HETATM row of model 1

        for i in range(len(infile)):
            lin=infile[i]
            #lins=string.split(infile[i])
            lins=infile[i].split()

            #record_name = string.strip(lin[0:6])
            record_name = lin[0:6].strip()

            if((record_name == 'ATOM' or record_name == 'HETATM') and this_frame == 1):
                true_index += 1
                first_frame_identity.append(self._pdb_atom_identity(lin))
                #atom.append(string.strip(lin[0:6]))		#	1-6		record name	
                atom.append(lin[0:6].strip())		#	1-6		record name	
                if lin[6:11] == '*****':
                    original_index.append(true_index)
                    substituted_serials.add(true_index)
                else:
                    source_serial = self._parse_pdb_id_field(
                        lin[6:11], pdb_id_mode, ambiguous_vmd_hex,
                        overflow_threshold=99999, ordinal=true_index,
                        label='atom serial')
                    original_index.append(source_serial)
                index.append(str(true_index))   	        #   set index so that > 99,999 atoms can be read and counted
                #this_name = string.strip(lin[12:16])		#	13-16		atom name
                this_name = lin[12:16].strip()
                #name.append(string.strip(lin[12:16]))		#	13-16		atom name
                name.append(lin[12:16].strip())		#	13-16		atom name
                if pdbscan:
                    loc.append(lin[16])
                else:
                    loc.append(' ')
                #this_resname = string.strip(lin[17:21])	#	18-20		residue name
                this_resname = lin[17:21].strip()	#	18-20		residue name
                resname.append(lin[17:21].strip())	#	18-20		residue name
                this_chain = lin[21]				#	22		chain identifier
                chain.append(lin[21])				#	22		chain identifier
                this_resid = self._parse_pdb_id_field(
                    lin[22:26], pdb_id_mode, ambiguous_vmd_hex,
                    overflow_threshold=9999, previous_value=previous_resid,
                    label='residue id')			#	23-26		residue sequence number
                previous_resid = this_resid
                original_resid.append(this_resid)			#	23-26		residue sequence number
                resid.append(this_resid)			#	23-26		residue sequence number
                rescode.append(lin[26])				#	27		code for insertion of residues
                x.append(lin[30:38])				#	31-38		Real(8.3) X: angstroms	
                y.append(lin[38:46])				#	39-46		Real(8.3) Y: angstroms	
                z.append(lin[46:54])				#	47-54		Real(8.3) Z: angstroms	
				
                residue_flag.append(False)

                if not pdbscan:

                    try:	
                        #occupancy.append(string.strip(lin[54:60]))      #	55-60		occupancy
                        occupancy.append(lin[54:60].strip())      #	55-60		occupancy
                        #this_occupancy =string.strip(lin[54:60])      #	55-60		occupancy
                        this_occupancy =lin[54:60].strip()      #	55-60		occupancy
                        if(occupancy[-1] == ''):
                            occupancy[-1] = "  1.00"
                            this_occupancy[-1] = "  1.00"
                    except Exception:
                        occupancy.append("  0.00")
                        this_occupancy = "  0.00"
                    try:
                        #beta.append(string.strip(lin[60:66]))		#	61-66		temperature factor
                        beta.append(lin[60:66].strip())		#	61-66		temperature factor
                        #this_beta = string.strip(lin[60:66])		#	61-66		temperature factor
                        this_beta = lin[60:66].strip()		#	61-66		temperature factor
                        if(beta[-1] == ''):
                            beta[-1] = "  0.00"
                    except Exception:
                        beta.append("  0.00")
                        this_beta = "  0.00"
                    try:
                        #segname.append(string.strip(lin[72:76]))	#	73-76		segment identifier
                        segname.append(lin[72:76].strip())	#	73-76		segment identifier
                        #this_segname = string.strip(lin[72:76])	#	73-76		segment identifier
                        this_segname = lin[72:76].strip()	#	73-76		segment identifier
                        if(segname[-1] == '' and this_chain !=''):
                            segname[-1] = this_chain
                            this_segname = this_chain
                    except Exception:
                        this_segname = ""
                        segname.append("")
                    try:
                        #element.append(string.strip(lin[76:78]))	#	77-78		element symbol
                        element.append(lin[76:78].strip())	#	77-78		element symbol
                        if(element[-1] == ''):
                            element[-1] = "  "
                    except Exception:
                        element.append("  ")
                    try:
                        #charge.append(string.strip(lin[78:80]))		#	79-80		charge on the atom
                        charge.append(lin[78:80].strip())		#	79-80		charge on the atom
                        if(charge[-1] == ''):
                            charge[-1] = "  "
                    except Exception:
                        charge.append("  ")

                else:
                    #occupancy.append(string.strip(lin[54:60]))      #	55-60		occupancy
                    occupancy.append(lin[54:60].strip())      #	55-60		occupancy
                    #this_occupancy =string.strip(lin[54:60])      #	55-60		occupancy
                    this_occupancy =lin[54:60].strip()      #	55-60		occupancy
                    #beta.append(string.strip(lin[60:66]))		#	61-66		temperature factor
                    beta.append(lin[60:66].strip())		#	61-66		temperature factor
                    #this_beta = string.strip(lin[60:66])		#	61-66		temperature factor
                    this_beta = lin[60:66].strip()		#	61-66		temperature factor
                    #segname.append(string.strip(lin[72:76]))	#	73-76		segment identifier
                    segname.append(lin[72:76].strip())	#	73-76		segment identifier
                    #this_segname = string.strip(lin[72:76])	#	73-76		segment identifier
                    this_segname = lin[72:76].strip()	#	73-76		segment identifier
                    #element.append(string.strip(lin[76:78]))	#	77-78		element symbol
                    element.append(lin[76:78].strip())	#	77-78		element symbol
                    #charge.append(string.strip(lin[78:80]))		#	79-80		charge on the atom
                    charge.append(lin[78:80].strip())		#	79-80		charge on the atom

                if(this_name not in unique_names): unique_names.append(this_name)
                if(this_resname not in unique_resnames): unique_resnames.append(this_resname)
                if(this_resid not in unique_resids): unique_resids.append(this_resid)
                if(this_chain not in unique_chains): unique_chains.append(this_chain)
                if(this_segname not in unique_segnames): unique_segnames.append(this_segname)
                if(this_occupancy not in unique_occupancies): unique_occupancies.append(this_occupancy)
                if(this_beta not in unique_betas): unique_betas.append(this_beta)
	
                #this_resname=(string.strip(lin[17:21]))
                this_resname=(lin[17:21].strip())
                this_moltype = self.moltype_for_resname(this_resname)
                moltype.append(this_moltype)
					
                if(true_index == num_atoms):				
                    if(printme): print('finished reading frame = ',this_frame)
                    if substituted_serials:
                        preserved_serials = {
                            value for position, value in enumerate(original_index, 1)
                            if position not in substituted_serials}
                        if substituted_serials.intersection(preserved_serials):
                            raise ValueError(
                                'PDB ***** atom serial position collides with a '
                                'preserved original atom serial')
                    index=numpy.array(index,int)
                    original_index=numpy.array(original_index,int)
                    resid=numpy.array(resid,int)
                    original_resid=numpy.array(original_resid,int)

                    x=numpy.array(x,config.COORD_DTYPE)
                    y=numpy.array(y,config.COORD_DTYPE)
                    z=numpy.array(z,config.COORD_DTYPE)
                    coor[0,:,0]=x ; coor[0,:,1]=y ; coor[0,:,2]=z
                    true_index = 0
                    x=[] ; y=[] ; z=[]
                    if(this_frame == 1):
                        unique_moltypes = self._unique_values(moltype)
                        self._atom=atom ; self._index=index  ; self._original_index = original_index ; self._name=name ; self._loc=loc ; self._resname=resname ; self._residue_flag = residue_flag
                        self._chain=chain ; self._resid=resid ; self._rescode=rescode ; self._original_resid=original_resid
                        self._occupancy=occupancy ; self._beta=beta ; self._segname=segname ; self._element=element
                        self._charge=charge ; self._moltype=moltype
                        self.classify_nucleic_moltypes()
                        unique_moltypes = self._moltypes
                        
                        self._number_of_names = len(unique_names) ; self._names = unique_names
                        self._number_of_resnames = len(unique_resnames) ; self._resnames = unique_resnames
                        self._number_of_resids = len(unique_resids) ; self._resids = unique_resids
                        self._number_of_chains = len(unique_chains) ; self._chains = unique_chains
                        self._number_of_segnames = len(unique_segnames) ; self._segnames = unique_segnames
                        self._number_of_occupancies = len(unique_occupancies) ; self._occupancies = unique_occupancies
                        self._number_of_betas = len(unique_betas) ; self._betas = unique_betas
                        self._number_of_moltypes = len(unique_moltypes) ; self._moltypes = unique_moltypes
                        if(fastread):
                            self._natoms=len(index)
                            break

                    this_frame += 1
            elif((record_name != 'ATOM' or record_name != 'HETATM' and record_name != 'CONECT') and this_frame == 1):
                header.append(lin)
	
            elif((record_name == 'ATOM' or record_name == 'HETATM') and this_frame > 1):
                true_index += 1
                # later frames contribute coordinates only, so each row must
                # describe the same atom as the same row of the first model
                identity = self._pdb_atom_identity(lin)
                expected = first_frame_identity[true_index-1]
                # some writers give the segment name in the first model only,
                # so compare it only when both rows carry one
                if not (identity[-1] and expected[-1]):
                    identity, expected = identity[:-1], expected[:-1]
                if identity != expected:
                    differences = ', '.join(
                        '%s %r != %r' % (label, found, first)
                        for label, found, first in zip(
                            self._PDB_ATOM_IDENTITY_FIELDS, identity, expected)
                        if found != first)
                    raise ValueError(
                        'PDB model %d, atom row %d does not match the atom in '
                        'model 1: %s' % (this_frame, true_index, differences))
                x.append(lin[30:38])				#	31-38		Real(8.3) X: angstroms	
                y.append(lin[38:46])				#	39-46		Real(8.3) Y: angstroms	
                z.append(lin[46:54])				#	47-54		Real(8.3) Z: angstroms	
		
                if(true_index == num_atoms):
                    if(printme): print('finished reading frame = ',this_frame)
                    x=numpy.array(x,config.COORD_DTYPE)
                    y=numpy.array(y,config.COORD_DTYPE)
                    z=numpy.array(z,config.COORD_DTYPE)
                    coor[this_frame-1,:,0]=x ; coor[this_frame-1,:,1]=y ; coor[this_frame-1,:,2]=z
                    true_index = 0
                    this_frame += 1		
                    x=[] ; y=[] ; z=[]

            elif ((record_name == 'CONECT') and pdbscan):
                # Format of CONECT line:
                # Record name CONECT followed by list of atom indexes in 6 
                # character columns. First is the base atom, following atoms 
                # are those connected to it. 
                # Input line is filtered to ignore blank columns.
                ndxs = [
                    self._parse_pdb_id_field(
                        lin[i:i+5], pdb_id_mode, ambiguous_vmd_hex,
                        overflow_threshold=99999, label='CONECT atom serial')
                    for i in range(6, len(lin), 5) if lin[i:i+5].strip()]
                if substituted_serials.intersection(ndxs):
                    raise ValueError(
                        'PDB CONECT endpoint depends on an unavailable '
                        '***** original atom serial')
                conect[ndxs[0]] = ndxs[1:]

        if(((this_frame - 1) != num_frames) and not fastread):
            if(printme): print('>>> WARNING: pdb file had ',num_frames,' file_io read ',this_frame-1,' frames')

        self._coor=numpy.array(coor)

        if 'check_zero_coor' in kwargs:
            self.check_for_all_zero_columns(self._coor)
			
        logger = logging.getLogger(__name__)
        try:
            unique_elements = self.element_filter()
        except PDBElementResolutionError:
            logger.error('Unable to resolve PDB element names while reading %s', filename, exc_info=True)
            raise

        self._number_of_elements = len(unique_elements) ; self._elements = unique_elements

        self._natoms=len(index)

        total_mass = self.calculate_mass()
        error = []

        if pdbscan and not fastread and substituted_serials:
            for line in header:
                if line[:6].strip() == 'CONECT':
                    endpoints = [self._parse_pdb_id_field(
                        line[j:j+5], pdb_id_mode, ambiguous_vmd_hex,
                        overflow_threshold=99999, label='CONECT atom serial')
                        for j in range(6, len(line), 5)
                        if line[j:j+5].strip()]
                    if substituted_serials.intersection(endpoints):
                        raise ValueError(
                            'PDB CONECT endpoint depends on an unavailable '
                            '***** original atom serial')

        if 'saspdbrx_topology' in kwargs:
            if kwargs['saspdbrx_topology']:	
                error = self.check_charmm_atomic_order_reorganize()
                return error

        self._header = header
        parsed_biomt = self._parse_biomt_header_records(header)
        if hasattr(self, 'setBiomt'):
            self.setBiomt(parsed_biomt)
        else:
            self._biomt = parsed_biomt
        self._conect = conect

        return 

    def create_conect_pdb_lines(self):
        """
            Output stored conect information in PDB record format.
            Indices are converted from those read in - original_index - to 
            those used in output.
            Format of CONECT line:
            Record name CONECT followed by list of atom indexes in 6 character 
            columns. First is the base atom, following atoms are those 
            connected to it.
        """

        original_conect = self.conect()
        original_indexs = self.original_index()
        indexs = self.index()
            
        # Convert from original to current indexing
        convert_index = dict(list(zip(original_indexs, indexs)))

        new_conect = {}

        for base, linked in original_conect.items():

            new_base = convert_index[base]
            new_linked = []

            for index in linked:
                new_linked.append(convert_index[index])

                new_conect[new_base] = new_linked

        # Output should be in the order of the atom indexes
        ordered_keys = sorted(new_conect.keys())

        conect_lines = []

        for base in ordered_keys:
            ndxs = ''.join([str(i).rjust(5) for i in new_conect[base]])
            conect_lines.append('CONECT' + str(base).rjust(5) + ndxs)

        return conect_lines
