"""This module handles the protein and all submitted molecules around it.
"""

import os
import shutil
import logging

import numpy as np

import checks

protein_logger = logging.getLogger('pymemdyn.protein')

try:
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from rdkit.Chem import PDBWriter
except:
    protein_logger.warning("""!! WARNING !! : No installation of rdkit was found. 
          itp files for ligands cannot be automatically generated and must be provided 
          manually.""")

class System(object):
    def __init__(self, **kwargs):
        protein_res_names = ["ALA", "ARG", "ASN", "ASP", "ASH", "CYS", "CYX", "GLN", "GLU", "GLY", "HIS", 
                             "HIE", "HID", "HIP", "HISE", "HISD", "HISH", "ILE", "LEU", "LYS", 
                             "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL", "NH2",]

        self.pdb = kwargs["pdb"]

        self.logger = logging.getLogger('pymemdyn.protein.System')
        self.logger.info('Initializing system') 

        self.protein_res = set()
        self.cofactor_res = set()

        with open(self.pdb, "r") as src:
            for line in src:
                if line.startswith("ATOM") or line.startswith("HETATM"):
                    res_name = line[17:21].strip()
                    if res_name in protein_res_names:
                        self.protein_res.add(res_name)
                    else:
                        self.cofactor_res.add(res_name)

        self.logger.info(f'The PDB file contains the following cofactors: {self.cofactor_res}')
        self.logger.info(f'The PDB file contains the following residues: {self.protein_res}')

    def split_system(self, **kwargs):
        self.ligand = kwargs["ligand"]
        self.waters = kwargs["waters"]
        self.ions = kwargs["ions"]

        # Extract protein.pdb
        tgt_prot = open('protein.pdb', "w")
        
        with open(self.pdb, "r") as src:
            chain = 0
            for line in src:
                if line.startswith("TER"):
                    tgt_prot.write(line)
                    chain += 1    
                      
                if line.startswith("ATOM") or line.startswith("HETATM"):
                    # add protein chain IDs
                    if line[21] == ' ':
                        line = line[:21] + (chr(ord('A') + chain) + line[22:])
                                            
                    # only save protein residues    
                    res_name = line[17:21].strip()
                    if res_name in self.protein_res:
                        tgt_prot.write(line) 
        
        self.logger.info(f'PDB file created containing protein(s): protein.pdb')

        # Extract cofactor pdb(s)
        cofactors = []
        if self.ligand:
            cofactors += self.ligand.split(',')
        if self.waters:
            cofactors += self.waters.split(',')
        if self.ions:
            cofactors += self.ions.split(',')

        for cofactor in cofactors:

            if cofactor == self.waters:
                filename = 'HOH'
            else:
                filename = cofactor

            if not os.path.exists(f'{filename}.pdb'):
                cf_pdb = open(f'{filename}.pdb', "w")
                with open(self.pdb, "r") as src:
                    for line in src:
                        if line.startswith("ATOM") or line.startswith("HETATM"):
                            res_name = line[17:21].strip()
                            if res_name == cofactor:
                                cf_pdb.write(line)
                
                self.logger.info(f'PDB file created containing cofactor: {filename}.pdb')
            else:
                self.logger.info(f'PDB file already exists containing cofactor: {filename}.pdb')


class ProteinComplex(object):
    def __init__(self, *args, **kwargs):
        self.cres = 0  # Central residue
        self.trans = [0, 0, self.cres]  # Module for translating complex
        self.logger = logging.getLogger('pymemdyn.protein.ProteinComplex')
        self.logger.info('Initializing protein complex.')

        for object in kwargs["objects"]:
            self.setObjects(object)
            self.logger.debug(f'set object: {object}')

    def setObjects(self, object):
        """
        Sets an object.
        """
        setattr(self, object.name, object)
    
    def getObjects(self, object):
        return getattr(self, object.name)
    property(getObjects, setObjects)
  
    def set_nanom(self):
        """
        Convert dimension measurements to nanometers for GROMACS
        """
        nanometer = 10
        self.gmx_prot_xy = self.prot_xy / nanometer
        self.gmx_prot_z = self.prot_z / nanometer
        if self.gmx_prot_z <= 15.565:
            self.gmx_emb_z = self.gmx_prot_z
        else:
            self.gmx_emb_z = 15.565


class Protein(object):
    def __init__(self, *args, **kwargs):
        """
        This is a proxy to determine if a protein is a Monomer or a Dimer
        """
        self.pdb = kwargs.get("pdb")
        self.dir = kwargs.get('owndir') or ''
        self.loop_fill = kwargs.get('loopfill') or ''
        self.proteinforcefield = kwargs.get('proteinforcefield')

        self.logger_prot = logging.getLogger('pymemdyn.protein.Protein')
                
        if not os.path.isfile(self.pdb):
            raise IOError("File '{0}' missing".format(self.pdb))

    def check_number_of_chains(self):
        """
        Determine if a PDB is a Monomer or a Oligomer
        """
        chains = []
        with open(self.pdb, "r") as pdb_fp:
            for line in pdb_fp:
                if (len(line) > 21) and (
                        line.startswith(("ATOM", "TER", "HETATM"))):
                    if (line[21] != " ") and (line[21] not in chains):
                        chains.append(line[21])
    
        if len(chains) < 2:
            return Monomer(pdb = self.pdb, chains = chains, dir = self.dir, loopfill = self.loop_fill, proteinforcefield=self.proteinforcefield)
        elif len(chains) >= 2:
            return Oligomer(pdb = self.pdb, chains = chains, dir = self.dir, loopfill=self.loop_fill, proteinforcefield=self.proteinforcefield)

    def calculate_center(self):
        """
        Determine center of the coords in the self.pdb.
        """
        with open(self.pdb, "r") as inf:
            lines = inf.readlines()
        
        n = []
        for line in lines:
            m =  line.split()
            if m[0] in ('ATOM', 'HETATM'):
                n.append(m[:9])
        matrix = np.array(n)
        coord = matrix[:, [6, 7, 8]]
        coord = coord.astype(float)
        mean_coord = np.mean(coord, axis=0)

        return mean_coord
        

class Monomer(object):
    def __init__(self, *args, **kwargs):
        self.name = "proteins"
        self.type = "proteins"
        self.pdb = kwargs["pdb"]
        self.proteinforcefield = kwargs.get('proteinforcefield')
        
        self.logger_monomer = logging.getLogger('pymemdyn.protein.Monomer')
        if not os.path.isfile(self.pdb):
            raise IOError("File '{0}' missing".format(self.pdb))

        self.group = "protlig"

        self.own_dir = kwargs['dir']
        self.loop_fill = kwargs['loopfill']
        self.chains = kwargs['chains']

        self.check_protein = checks.CheckProtein(
                pdb=self.pdb,
                chains=self.chains, 
                tgt='missingLoops.txt', 
                loop_fill = self.loop_fill
                )
        
        self.broken_chains = self.check_protein.make_ml_pir(work_dir=self.own_dir)
        
        if self.broken_chains != []:
            self.logger_monomer.info('Broken chains: {}'.format(self.broken_chains))
            system_file = self.pdb.replace('.pdb', '-modeller.pdb')
            system_pdbs = []
            for chain in self.chains:
                if chain in self.broken_chains:
                    self.logger_monomer.debug('MODELLER input: {}'.format(self.pdb.replace('.pdb', f'_{chain}.pdb')))
                    system_pdbs.append(self.check_protein.refine_protein(knowns=self.pdb.replace('.pdb', f'_{chain}.pdb'), chain=chain))
                else:
                    system_pdbs.append(self.pdb.replace('.pdb', f'_{chain}.pdb'))
 
            with open(system_file, 'w') as output_file:
                for file_idx, pdb_file in enumerate(system_pdbs):
                    with open(pdb_file, 'r') as file:
                        for line in file:
                            output_file.write(line)

            self.pdb = system_file

            # overwrite protein-his.pdb file
            #os.remove(self.pdb_hist)
            #os.rename(system_file, self.pdb_hist)

        self.pdb_hist = self._setRes() 

        return 

    def _setRes(self):
        """
        Change Histidines and Cysteins in pdb to the format preferred by gromacs.
        Only applies conversions for OPLS-AA forcefield.
        """
        tgt = open(self.pdb.replace(".pdb", "-his.pdb"), "w")
        self.pdb_his = tgt.name
        
        is_opls = self.proteinforcefield and self.proteinforcefield.lower() in ["oplsaa","oplsaam"]

        for line in open(self.pdb, "r"):
            if len(line.split()) > 3 and is_opls:
                if line.split()[3] == "HIE":
                    tgt.write(line.replace('HIE ','HISE'))
                elif line.split()[3] == "HID":
                    tgt.write(line.replace('HID ','HISD'))
                elif line.split()[3] == "HIP":
                    tgt.write(line.replace('HIP ','HISH'))
                elif line.split()[3] == "CYX":
                    tgt.write(line.replace('CYX ','CYS '))
                else:
                    tgt.write(line)
            else:
                tgt.write(line)
            
        tgt.close()

        return tgt.name

class Oligomer(Monomer):
    def __init__(self, *args, **kwargs):
        super(Oligomer, self).__init__(self, *args, **kwargs)

        self.chains = kwargs.get("chains")
        self.points = dict.fromkeys(self.chains, [])
        

class CalculateLigandParameters(object):
    def __init__(self):
        """
        Prepare cofactors for pymemdyn run. 

        .itp files are generated by ligpargen (if not provided).
        """
        self.logger = logging.getLogger('pymemdyn.protein.CalculateLigandParameters')
        self.logger.info('initialization of CalculateLigandParameters started')

        if self.ligand:
            ligands = self.ligand.split(',')
            self.logger.debug(f'List of ligands: {ligands}')
            
            charges = self.ligand_charge.split(',')
            if len(charges) != len(ligands) or charges == ['']:
                charges = [0] * len(ligands)
            self.logger.debug(f'List of charges: {charges}')

            index = 0
            for lig in ligands:
                charge = int(charges[index])
                index += 1
                if os.path.exists(lig + ".ff") == True:
                    self.logger.info('All ligand parameter (.itp and .ff) files present.')
                    pass

                else:
                   self.logger.info(f'Ligand parameter file {lig}.ff not found.')
                   if os.path.exists(lig + ".itp") == False:
                       self.logger.info(f'Ligand parameter file {lig}.itp not found.')
                       if self.ligandforcefield == "ligpargen":
                           self.logger.info('Ligand parameter files will be generated with Ligpargen.')
                           CalculateLigandParameters.create_itp(self, lig, charge)
                       else:
                           self.logger.info(f'Ligand parameter files will be generated with OpenFF ({self.ligandforcefield}).')
                           CalculateLigandParameters.create_itp_openff(self, lig, charge)
                type_prefix = "opls_" if self.ligandforcefield == "ligpargen" else f"{lig}_"
                CalculateLigandParameters.lpg2pmd(self, lig, index, type_prefix)

    def create_itp(self, ligand: str, charge: int) -> None:
        """Call ligpargen to create gromacs itp file and corresponding openmm
        pdb file. Note that original pdb file will be replaced by opnemm pdb
        file.

        :param pdbfile: string containing local path to pdb of molecule. In commandline -i.
        :param charge: interger charge of molecule. In commandline -c.
        :param numberOfOptimizations: number of optimizations done by ligpargen. In cmdline -o.

        :returns: None

        Writes itp file and new pdf file to current dir. old pdb is saved in dir ligpargenInput. 
        unneccessary ligpargen output is saved in dir ligpargenOutput.
        """
        try:
            import ligpargen.ligpargen as lpg
        except ImportError:
            message = (f'!! WARNING !! : No installation of ligpargen was found, so the itp file of {ligand} '
                       f'cannot be generated automatically. Please provide {ligand}.itp manually.')
            self.logger.warning(message)
            raise ImportError(message)

        workdir = 'ligpargenOutput_' + ligand
        if os.path.exists(workdir):
            shutil.rmtree(workdir)
            self.logger.debug(f'Removed {workdir}')        
        
        inputdir = 'ligpargenInput_' + ligand
        if os.path.exists(inputdir):
            shutil.rmtree(inputdir)
            self.logger.debug(f'Removed {inputdir}')
      
        pdb_lpg = CalculateLigandParameters.process_pdb(self, ligand, charge)

        try:
            self.logger.info(f'Calculating ligand parameters for {ligand} using LigParGen. ifile: {pdb_lpg}')
            mol = lpg.LigParGen(
                ifile=pdb_lpg, 
                molname=f'{ligand}', 
                workdir=workdir, 
                resname=ligand, 
                charge=charge, 
                numberOfOptimizations=0     # Increasing the optimizations causes the ligand to shift
                )
            self.logger.info(f'Calculated ligand parameters for {ligand} using LigParGen.')
        except:
            self.logger.warning(f'LigParGen unable to calculate ligand parameters for {ligand}.')

        mol.writeAllOuputs()

        # Only save necessary files
        os.mkdir(inputdir)
        os.rename(f'{ligand}.pdb', inputdir+'/'+f'{ligand}.pdb')
        os.rename(workdir+'/'+ligand+'.gmx.itp', ligand+'.itp')
        os.rename(workdir+'/'+ligand+'.openmm.pdb', ligand+'.pdb')

        return

    def create_itp_openff(self, ligand: str, charge: int) -> None:
        """OpenFF equivalent of create_itp: writes {ligand}.itp and H-complete {ligand}.pdb.
        Original pdb is saved in openffInput_<lig>, raw OpenFF output in openffOutput_<lig>."""
        workdir = 'openffOutput_' + ligand
        if os.path.exists(workdir):
            shutil.rmtree(workdir)
        inputdir = 'openffInput_' + ligand
        if os.path.exists(inputdir):
            shutil.rmtree(inputdir)

        pdb_off = CalculateLigandParameters.process_pdb(self, ligand, charge)
        sdf_off = pdb_off[:-4] + '.sdf'      # same atoms as pdb_off, with bond orders (written by process_pdb)

        try:
            from openff.toolkit import Molecule, ForceField
            rdmol = Chem.MolFromMolFile(sdf_off, removeHs=False)
            Chem.AssignStereochemistryFrom3D(rdmol)
            names = [line[12:16].strip() for line in open(pdb_off) if line.startswith(("ATOM", "HETATM"))]
            mol = Molecule.from_rdkit(rdmol, allow_undefined_stereo=True, hydrogens_are_explicit=True)
            for atom, name in zip(mol.atoms, names):
                atom.name = name    # keep PDB atom names
            mol.name = ligand     # atom types become <ligand>_N
            self.logger.info(f'{ligand} perceived as {Chem.MolToSmiles(Chem.RemoveHs(rdmol))}')
            interchange = ForceField(self.ligandforcefield).create_interchange(mol.to_topology())
            self.logger.info(f'Calculated ligand parameters for {ligand} using {self.ligandforcefield}.')
        except Exception as e:
            self.logger.warning(f'OpenFF unable to calculate ligand parameters for {ligand}: {e}')
            raise

        os.mkdir(workdir)
        interchange.to_top(workdir + '/' + ligand + '.top')
        os.rename(sdf_off, workdir + '/' + sdf_off)

        # Only save necessary files
        os.mkdir(inputdir)
        os.rename(f'{ligand}.pdb', inputdir+'/'+f'{ligand}.pdb')
        os.rename(workdir+'/'+ligand+'.top', ligand+'.itp')
        os.rename(pdb_off, ligand+'.pdb')
        return
   
    def process_pdb(self, ligand, charge):
        """Write {ligand}_lpg.pdb: the ligand with all hydrogens, in its position in {ligand}.pdb.
        For OpenFF, {ligand}_lpg.sdf (same atoms and order, with bond orders) is also written.

            1. The ligand is {ligand}.pdb, extracted from the complex (one copy).
            2. If {ligand}.pdb already has hydrogens, they are used as they are. RDKit perceives the bond
               orders from the hydrogens and the charge, which checks that no hydrogens are missing; OpenFF
               uses these bond orders, LigParGen gets {ligand}.pdb as it is and perceives them itself.
            3. Otherwise, the bond orders are taken from an SDF: {ligand}.sdf given by the user (LigParGen
               also accepts {ligand}.mol2), which must have the charge stated by the user (--lc).
               If no SDF is given, the SDF of the PDB-CCD database is used when {ligand} is a PDB ligand 
               code (1-3 letters/digits), the ligand is neutral and the entry is the same molecule (needs internet access: 
               if the PDB-CCD database cannot be reached, the run stops).
            4. If neither is available and the ligand charge is zero, Open Babel predicts the bond orders
               from the 3D structure (warning).
        RDKit then adds the hydrogens (AddHs) to the ligand in its position in {ligand}.pdb.
        The charge of the molecule must match the charge defined by the user (--lc).
        """
        openff = self.ligandforcefield != "ligpargen"
        pdbfile_lpg = f'{ligand}_lpg.pdb'
        files = f'{ligand}.sdf' if openff else f'{ligand}.sdf/{ligand}.mol2'    # OpenFF does not accept MOL2
        provide = f'Please provide {files} with the intended protonation state, or {ligand}.pdb with all hydrogens.'

        def stop(message):
            self.logger.warning(message)
            raise ValueError(message)

        # 1. Identify the ligand (extracted from the complex by System.split_system): one copy
        atom_lines = [line for line in open(f'{ligand}.pdb') if line.startswith(('ATOM', 'HETATM'))]
        if not atom_lines:
            stop(f'No residue named {ligand} was found in the PDB complex. The ligand name (-l) must match '
                 'the residue name in the PDB file exactly (case-sensitive).')
        copies = sorted({line[21] + line[22:26].strip() for line in atom_lines})
        if len(copies) > 1:
            stop(f'{ligand} appears {len(copies)} times in the PDB complex (chain and residue number: '
                 f'{", ".join(c.strip() for c in copies)}). PyMemDyn parametrizes one copy per ligand name: '
                 'please give each copy its own residue name.')
        ref_molecule = Chem.MolFromPDBFile(f'{ligand}.pdb', removeHs=False)
        if ref_molecule is None:
            stop(f'RDKit could not read {ligand}.pdb.')
        heavy_molecule = Chem.RemoveAllHs(ref_molecule)

        has_hydrogens = CalculateLigandParameters.molecule_has_hydrogens(ref_molecule)
        self.logger.info(f"Molecule has explicit hydrogens: {has_hydrogens}")
        self.logger.info(f'Charge of {ligand} was defined by the user as {charge}.')

        # 2. Hydrogens already in {ligand}.pdb: used as they are
        if has_hydrogens:
            for ext in ('sdf', 'mol2'):
                if os.path.exists(f'{ligand}.{ext}'):
                    self.logger.info(f'{ligand}.pdb already has hydrogens, so {ligand}.{ext} is not used.')

            # Bond orders from the hydrogens and the charge: needed by OpenFF, and for both force fields
            # a check that no hydrogens are missing and that the charge (--lc) is right
            from rdkit.Chem import rdDetermineBonds
            tgt_molecule = Chem.MolFromPDBFile(f'{ligand}.pdb', removeHs=False, sanitize=False)
            try:
                rdDetermineBonds.DetermineBondOrders(tgt_molecule, charge=charge)
                Chem.SanitizeMol(tgt_molecule)
            except Exception as e:
                stop(f'The hydrogens of {ligand}.pdb do not match its charge ({charge}): some hydrogens may be '
                     f'missing, or the charge (--lc) may be wrong (RDKit: {e}). ' + provide)
            self.logger.info(f'Bond orders of {ligand} perceived from its hydrogens: '
                             f'{Chem.MolToSmiles(Chem.RemoveHs(tgt_molecule))}')

            if not openff:
                writer = PDBWriter(pdbfile_lpg)
                writer.write(ref_molecule)
                writer.close()
                return pdbfile_lpg      # LigParGen gets {ligand}.pdb as it is and perceives the bond orders itself

        else:
            def assign(template):
                """Bond orders and charges of template copied onto the heavy atoms of {ligand}.pdb (None if they differ)."""
                if template is None:
                    return None
                template = Chem.RemoveAllHs(template)
                if template.GetNumAtoms() != heavy_molecule.GetNumAtoms():
                    return None
                try:
                    return AllChem.AssignBondOrdersFromTemplate(template, heavy_molecule)
                except ValueError:
                    return None

            template, source = None, None

            # 3. SDF given by the user (LigParGen also accepts MOL2), with the charge stated by the user (--lc)...
            readers = [('sdf', Chem.MolFromMolFile)] + ([] if openff else [('mol2', Chem.MolFromMol2File)])
            for ext, reader in readers:
                if os.path.exists(f'{ligand}.{ext}'):
                    source = f'{ligand}.{ext}'
                    template = reader(source, removeHs=False)
                    if template is not None and Chem.GetFormalCharge(template) != charge:
                        stop(f'{source} and the stated charge (--lc) are not identical: {source} has a charge of '
                             f'{Chem.GetFormalCharge(template)}, --lc is {charge}.')
                    if assign(template) is None:
                        stop(f'{source} could not be read or does not contain the same molecule as {ligand}.pdb.')
                    break
            if template is None and openff and os.path.exists(f'{ligand}.mol2'):
                self.logger.warning(f'{ligand}.mol2 is not used: OpenFF only accepts {ligand}.sdf.')

            # If no SDF file is given, SDF from the PDB-CCD database: neutral ligands with a PDB ligand code (needs internet access)
            pdb_code = ligand.isalnum() and len(ligand) <= 3
            if template is None and charge == 0 and pdb_code:
                self.logger.info(f'No {files} given. Retrieving the SDF of {ligand} from the PDB-CCD database.')
                ccd, reached = CalculateLigandParameters.ccd_template(self, ligand)
                if not reached:     # e.g. run on a cluster node without internet access: no Open Babel
                    stop(f'The PDB-CCD database could not be reached (no internet access?), so the SDF of '
                         f'{ligand} could not be retrieved. ' + provide)
                if assign(ccd) is not None:
                    template, source = ccd, f'the PDB-CCD database ({ligand.upper()})'
                else:
                    self.logger.warning(f'{ligand} could not be found on the PDB-CCD database'
                                        + (' (that entry is a different molecule).' if ccd is not None else '.'))

            # 4. If SDF not given or found, Open Babel is used. (neutral ligands only)
            if template is None and charge == 0:
                warning = (f'No {files} given, and {ligand} '
                           + ('is not on the PDB-CCD database. ' if pdb_code else
                              'is not a PDB ligand code (1-3 letters/digits). '))
                if openff:
                    warning += f'Providing {ligand}.sdf is strongly recommended. '
                self.logger.warning(warning + f'Open Babel will be used to predict the bond orders of {ligand}, '
                                    'and the hydrogens will be added based on that prediction.')
                template = CalculateLigandParameters.openbabel_template(self, heavy_molecule)
                source = 'Open Babel'
                if assign(template) is None:
                    template = None

            if template is None:
                if charge != 0:
                    stop(f'{ligand} is charged ({charge}), so its bond orders cannot be taken from the PDB-CCD '
                         'database or Open Babel. ' + provide)
                stop(f'PyMemDyn is not able to add hydrogens to {ligand}. ' + provide)
            if Chem.GetFormalCharge(template) != charge:
                stop(f'{source} gives {ligand} a charge of {Chem.GetFormalCharge(template)}, but its charge was '
                     f'defined as {charge}. PyMemDyn cannot change protonation states. ' + provide)

            # Bond orders from the SDF (or Open Babel), then RDKit adds the hydrogens
            molecule = assign(template)
            if source == 'Open Babel':
                self.logger.warning(f'Bond orders of {ligand} were predicted by Open Babel and may be wrong. '
                                    f'Please check the perceived molecule: {Chem.MolToSmiles(molecule)}')
            else:
                self.logger.info(f'Bond orders of {ligand} taken from {source}: {Chem.MolToSmiles(molecule)}')
            self.logger.warning(f'{ligand}.pdb has no hydrogens. RDKit will add them using the bond '
                                f'orders from {source}.')
            tgt_molecule = Chem.AddHs(molecule, addCoords=True, addResidueInfo=True)
            self.logger.info(f'Added {tgt_molecule.GetNumAtoms() - molecule.GetNumAtoms()} hydrogens to {ligand}.')

        # Write the ligand with hydrogens (one residue, named as in {ligand}.pdb); OpenFF also reads the SDF
        res_nr = None
        resname = f'{atom_lines[0][17:21].strip():>3}'     # columns 18-20, or 18-21 for 4-character names
        with open(pdbfile_lpg, "w") as pdbfile_lpg_file:
            for line in Chem.MolToPDBBlock(tgt_molecule).splitlines(keepends=True):
                if line.startswith("ATOM") or line.startswith("HETATM"):
                    if res_nr is None:
                        res_nr = line[20:27]
                    line = line[:17] + resname + res_nr[len(resname) - 3:] + line[27:]
                pdbfile_lpg_file.write(line)
        if openff:
            Chem.MolToMolFile(tgt_molecule, f'{ligand}_lpg.sdf')

        return pdbfile_lpg

    def ccd_template(self, ligand):
        """(molecule, reached): the molecule named {ligand} in the PDB-CCD database (None if it is not there),
        and whether the database could be reached (False e.g. without internet access)."""
        import urllib.request
        import urllib.error
        url = f'https://files.rcsb.org/ligands/download/{ligand.upper()}_ideal.sdf'
        try:
            with urllib.request.urlopen(url, timeout=10) as response:
                return Chem.MolFromMolBlock(response.read().decode()), True
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None, True
            self.logger.info(f'PDB-CCD database error for {ligand}: {e}')
            return None, False
        except Exception as e:
            self.logger.info(f'PDB-CCD database could not be reached for {ligand}: {e}')
            return None, False

    def openbabel_template(self, molecule):
        """Bond orders guessed by Open Babel from the molecule's 3D geometry."""
        try:
            from openbabel import pybel
        except ImportError:
            self.logger.warning('No installation of OpenBabel was found.')
            return None
        obmol = pybel.readstring('pdb', Chem.MolToPDBBlock(molecule))
        return Chem.MolFromMolBlock(obmol.write('mol'))

    def molecule_has_hydrogens(mol):
        """Check if the molecule has hydrogen atoms."""
        for atom in mol.GetAtoms():
            if atom.GetAtomicNum() == 1:  # Hydrogen has atomic number 1
                return True
        return False

    def lpg2pmd(self, cofactor, index, type_prefix, *args, **kwargs):
        """
        Converts LigParGen/OpenFF structure files to PyMemDyn input files.

        Original files are stored as something_backup.pdb or something_backup.itp.
        """
        # Safeguard for deleting files
        if not os.path.isfile(self.own_dir + "/" + cofactor + ".ff"):    
            shutil.copy(self.own_dir + "/" + cofactor + ".itp", self.own_dir + "/" + cofactor + "_backup.itp")
            shutil.copy(self.own_dir + "/" + cofactor + ".pdb", self.own_dir + "/" + cofactor + "_backup.pdb")
    
            old_itp = open(self.own_dir + "/" + cofactor + ".itp", "r") 
            old_pdb = open(self.own_dir + "/" + cofactor + ".pdb", "r")
            
            lines_itp = old_itp.readlines()
            lines_pdb = old_pdb.readlines()
            old_itp.close()
            old_pdb.close()
                    
            new_itp = open(self.own_dir + "/" + cofactor + ".itp", "w")
            new_ff = open(self.own_dir + "/" + cofactor + ".ff", "w")
            new_pdb = open(self.own_dir + "/" + cofactor + ".pdb", "w")
    
            self.lig_ID = 'L'+str(str(index).zfill(2))
            
            split = False
            section = None
            tmp_ff = []
            tmp_itp = []
    
            for line in lines_itp:
                line = line.replace(type_prefix, f"{self.lig_ID}__")
                if line.strip().startswith("["):
                    section = line.strip()
                if section in ("[ system ]", "[ molecules ]"):
                    continue    # only present in OpenFF .top; pymemdyn writes its own
                if "[ defaults ]" in line:
                    # find location of defaults content
                    loc_content_of_defaults = lines_itp.index(line) + 2
                    # also remove content
                    lines_itp.pop(loc_content_of_defaults)
                    # now also do nothing else on this line
                    continue             
                if "[ moleculetype ]" in line:
                    split = True    
                if split == False: 
                    if f"{self.lig_ID}__" not in line:
                        new_ff.write(line)
                    else:
                        tmp_ff.append(line.split())         
                        
                if split == True:
                    data = line.split()
                    # molecule name = first non-comment line of [ moleculetype ]
                    if section == "[ moleculetype ]" and data and data[0][0] not in ";[":
                        if data[0] != self.lig_ID:
                            line = line.replace(data[0], self.lig_ID, 1)

                    if f"{self.lig_ID}__" in line:
                        tmp_itp.append(line.split())
                        if data[3] != self.lig_ID:      # residue name column of [ atoms ]
                            line = line.replace(f" {data[3]} ", f" {self.lig_ID} ", 1)

                    new_itp.write(line)
    
            for i in tmp_itp:
                for j in tmp_ff:
                    if i[1] == j[0]:
                        j[1] = i[4]
                        j.insert(2, i[2])
                        new_ff.write("\t".join(j) + "\n")
    
            for line in lines_pdb:
                cols = line.split()
                if cols[0] == "HETATM":     # Maestro does this.
                    line = line.replace("HETATM", "ATOM  ")
                    cols[0] = "ATOM"
                if "ATOM" in cols[0]: 
                    if cols[3] != self.lig_ID:
                        line = line.replace(cols[3], self.lig_ID)
                if "REMARK" in cols[0]:
                    continue # Do not write remarks in new pdb file
                        
                new_pdb.write(line)
            
            new_itp.close()
            new_ff.close()
            new_pdb.close()


class Compound(object):
    """
    This is a super-class to provide common functions to added compounds
    """
    def __init__(self, *args, **kwargs):
        self.name = kwargs["name"]
        self.ID = kwargs["ID"]
        self.check_files(self.pdb, 
                         # self.itp
                         )

    def check_files(self, *files):
        """
        Check if files passed as *args exist
        """
        for src in files:
            if not os.path.isfile(src):
                raise IOError("File {0} missing".format(src))
            
    def calculate_center(self):
        """
        Determine center of the coords in the self.pdb using column-based parsing.
        """
        try:
            with open(self.pdb, "r") as inf:
                lines = inf.readlines()
        except:
            with open(self, "r") as inf:
                lines = inf.readlines()

        coords = []
        for line in lines:
            record_type = line[:6].strip()
            if record_type in ('ATOM', 'HETATM'):
                x = float(line[30:38].strip())
                y = float(line[38:46].strip())
                z = float(line[46:54].strip())
                coords.append([x, y, z])

        matrix = np.array(coords)
        mean_coord = np.mean(matrix, axis=0)
        return mean_coord

    def correct_resid(self, pdb, resid):
        """
        Correct the residue id to the specified residue id.
        """
        with open(pdb, 'r') as file:
            lines = file.readlines()

        # Modify the lines with new residue identifier
        with open(pdb, 'w') as file:
            for line in lines:
                if line.startswith("ATOM") or line.startswith("HETATM"):
                    # PDB format specifies residue identifier in columns 23-26 (inclusive)
                    modified_line = line[:17] + resid + line[20:]
                    file.write(modified_line)
                else:
                    # Write the line as is if it's not an atom or heteroatom record
                    file.write(line)

class Ligand(Compound):
    def __init__(self, *args, **kwargs):
        self.logger_lig = logging.getLogger('pymemdyn.protein.Ligand')
        self.type = "ligand"
        self.pdb = kwargs["pdb"]
        self.itp = kwargs["itp"]
        super(Ligand, self).__init__(self, *args, **kwargs)

        self.group = "protlig"

        self.force_field = kwargs["ff"]

        self.check_forces()
        try:
            self.center = self.calculate_center()
            self.logger_lig.debug(f'Center of {self.pdb} at {self.center}')
        except:
            self.logger_lig.warning('Could not calculate center of ligand. Please \
                                    check ligand alignment manually.')


    def check_forces(self):
        """
        A force field must give a set of forces which match every atom in
        the pdb file. This showed particularly important to the ligands, as they
        may vary along a very broad range of atoms
        """
        # The itp matches each residue in the ligand pdb with the force field
        atoms_def = False
        molecules = {}
        for line in open(self.itp, "r"):
            if "[ atoms ]" in line:
                atoms_def = True
            if "[ bonds ]" in line: # Assuming here that '[ bonds ]' immediately 
                atoms_def = False   # follows '[ atoms ]'.
            if atoms_def and not line.startswith(";"):
                data = line.split()
                if len(data) > 6:
                    if data[3] not in molecules.keys(): molecules[data[3]] = {}
                    #{"LIG": {"C1": "TC1"},}
                    molecules[data[3]][data[4]] = data[1]

        atoms = {}
        # The force field matches each atom in the pdb with one line
        for line in open(self.force_field, "r"):
            if not line.startswith(";"):
                if (len(line.split()) > 6):
                    #{"TC1": "C1"}
                    atoms[line.split()[0]] = line.split()[1]

        # The pdb has the name of the atom in the third position.
        # Here we cross-check all three files to match their harvested values
        for line in open(self.pdb, "r"):
            data = line.split()
            if len(data) > 6:
                if molecules[data[3]][data[2]] not in atoms.keys():
                    # Some atoms in the pdb have no definition in the parameters
                    # file lig.ff
                    # TODO : Maybe add a guessing function, although it might
                    # just be better to give a better error message stating
                    # to check consistency between the pdb file and the
                    # .ff (parameters) file
                    print ("Atom {0} has no field definition".format(data[1]))

                if atoms[molecules[data[3]][data[2]]] not in\
                    molecules[data[3]].keys():
                    print ("Atom {0} has a wrong field definition. Check .pdb \
                    and .ff files consistency".format(
                        data[1]))
                    print ("Atom names in lig.pdb")
                    print (molecules[data[3]].keys())
                    print ("Atom name in lig.ff")
                    print (atoms[molecules[data[3]][data[2]]])

        return True
    

class CrystalWaters(Compound):
    def __init__(self, *args, **kwargs):
        self.logger_cw = logging.getLogger('pymemdyn.protein.CrystalWaters')
        self.type = "waters"
        self.pdb = kwargs["pdb"]
        self.correct_resid(self.pdb, 'HOH')
        self.itp = kwargs["itp"]
        super(CrystalWaters, self).__init__(self, *args, **kwargs)

        self.group = "wation"
        self.posre_itp = f"posre_{self.ID}.itp"
        self._setITP()
        self._n_waters = self.count_waters()
        try:
            self.center = self.calculate_center()
            self.logger_cw.debug(f'Center of {self.pdb} at {self.center}')
        except:
            self.logger_cw.warning('Could not calculate center of crystal waters. Please check crystal waters alignment manually.')        
                
    def setWaters(self, value):
        """
        Set crystal waters
        """
        self._n_waters = value

    def getWaters(self):
        """
        Get the crystal waters
        """
        return self._n_waters
    number = property(getWaters, setWaters)

    def count_waters(self):
       """
       Count and set the number of crystal waters in the pdb
       """
       return int(len([x for x in open(self.pdb, "r") if self.ID in x])/3)

    def _setITP(self):
        """
        Create the itp to this structure
        """
        s = "\n".join([
            "; position restraints for crystallographic waters (resn HOH)",
            "[ position_restraints ]",
            ";  i funct       fcx        fcy        fcz",
            "   1    1       1000       1000       1000"])

        tgt = open(self.posre_itp, "w")
        tgt.writelines(s)
        tgt.close()


class Ions(Compound):
    def __init__(self, *args, **kwargs):      
        self.logger_ions = logging.getLogger('pymemdyn.protein.Ions')
        self.type = "ions"
        self.pdb = kwargs["pdb"]
        self.itp = kwargs["itp"]
        super(Ions, self).__init__(self, *args, **kwargs)
        
        self.group = "wation"
        self.posre_itp = f"posre_{self.ID}.itp"
        self._setITP()
        self._n_ions = self.count_ions()
        try:
            self.center = self.calculate_center()
            self.logger_ions.debug(f'Center of {self.pdb} at {self.center}')
        except:
            self.logger_ions.warning('Could not calculate center of ions. Please \
                                    check ions alignment manually.')

    def setIons(self, value):
        """
        Sets the crystal ions
        """
        self._n_ions = value

    def getIons(self):
        """
        Get the crystal ions
        """
        return self._n_ions
    number = property(getIons, setIons)

    def count_ions(self):
        """
        Count and set the number of ions in the pdb
        """
        ions = ["NA", "NA+", "SOD", "K", "CA", "MG", "CL", "CL-", 
                "CHL", "LI", "RB", "CS", "F", "BR", "I"]
        ion_count = 0
        for line in open(self.pdb, "r"):
           if len(line.split()) > 2:
               if line.split()[2] in ions:
                   ion_count += 1
        if ion_count == 0:
            self.logger_ions.warning(f'Ion identifier ({self.ID}) not in {ions}. Please make sure the ID links correctly to ions.itp.')
        
        return ion_count

    def _setITP(self):
        """
        Create an itp file for this structure
        """
        s = "\n".join([
            "; position restraints for ions (resn NA, K, CA, MG, CL, ZN)",
            "[ position_restraints ]",
            ";  i funct       fcx        fcy        fcz",
            "   1    1       1000       1000       1000"])

        tgt = open(self.posre_itp, "w")
        tgt.writelines(s)
        tgt.close()
