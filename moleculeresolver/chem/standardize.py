"""Structure standardization: metals, isotopes, zwitterions, resonance."""

import copy
from functools import cache
from typing import Optional
import warnings
from rdkit import Chem
from rdkit.Chem import rdmolops
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.rdchem import ResonanceMolSupplierCallback


class EmptyResonanceMolSupplierCallback(ResonanceMolSupplierCallback):
    """
    A callback class that does nothing when called.

    This class is a workaround for the issue described in
    https://github.com/rdkit/rdkit/issues/6704.

    It inherits from ResonanceMolSupplierCallback but overrides the __call__
    method to do nothing, effectively suppressing any callback behavior.
    """

    def __call__(self) -> None:
        """
        Override the call method to do nothing.

        This method is called when an instance of this class is invoked as a function.
        It intentionally does nothing as a workaround for the RDKit issue.

        Returns:
            None
        """
        pass


class StandardizationMixin:
    """Mixin for MoleculeResolver: structure standardization: metals, isotopes, zwitterions, resonance."""

    @cache
    def try_disconnect_more_metals(self, SMILES: str) -> str:
        """
        Attempt to disconnect additional metal atoms in a molecule represented by a SMILES string.

        This method performs a more extensive metal disconnection process than the standard
        RDKit metal disconnector. It includes more metals and handles specific cases like
        mercury (Hg) correctly: https://github.com/rdkit/rdkit/discussions/6729
        if the issue for Hg is a bug, this should be replaced by the metal disconnector from rdkit

        Args:
            SMILES (str): The input SMILES string representing the molecule.

        Returns:
            str: The SMILES string of the molecule after attempting to disconnect metals.
            If no changes are made, the original SMILES string is returned.

        Notes:
            - Uses caching to improve performance for repeated calls with the same input.
            - Employs a custom SMARTS pattern to identify metal-nonmetal bonds.
            - If the input SMILES is invalid or no metal disconnection is possible, the original SMILES is returned.
            - Particularly useful for handling cases where the standard RDKit metal disconnector may not be sufficient
              or may have known issues (e.g., with mercury compounds).
        """
        metals = "[#3,#11,#19,#37,#55,#87,#4,#12,#20,#38,#56,#88,#21,#22,#23,#24,#25,#26,#27,#28,#29,#30,#13,#31,#39,#40,#41,#42,#43,#44,#45,#46,#47,#48,#49,#50,#72,#73,#74,#75,#76,#77,#78,#79,#80,#81,#82,#83]"
        SMARTS = f"{metals}~[B,C,#14,P,#33,#51,S,#34,#52,F,Cl,Br,I,#85]"
        mol = Chem.MolFromSmiles(SMILES)
        if not mol:
            return SMILES
        patt = Chem.MolFromSmarts(SMARTS)
        hit_ats = list(mol.GetSubstructMatches(patt))
        if not hit_ats:
            return SMILES

        property_name = "molecule_resolver_charge"
        cation_charges = {}
        bonds_to_be_broken = []
        for cation_id, anion_id in hit_ats:
            cation = mol.GetAtomWithIdx(cation_id)
            if cation_id not in cation_charges:
                cation_charge = cation.GetTotalDegree()
                cation_charges[cation_id] = cation_charge
                cation.SetIntProp(property_name, cation_charge)
            else:
                cation_charge = cation_charges[cation_id]

            bond_to_be_broken = mol.GetBondBetweenAtoms(cation_id, anion_id)
            bonds_to_be_broken.append(bond_to_be_broken.GetIdx())

            anion_charge = -1 * int(bond_to_be_broken.GetBondType())
            anion = mol.GetAtomWithIdx(anion_id)
            anion.SetIntProp(property_name, anion_charge)
            cation_charges[cation_id] += anion_charge

        if not all(v == 0 for v in cation_charges.values()):
            return SMILES  # charge missmatch

        fragment_mols = rdmolops.GetMolFrags(
            rdmolops.FragmentOnBonds(mol, bonds_to_be_broken), asMols=True
        )

        ion_mols = []
        for m in fragment_mols:
            rwmol = Chem.RWMol(m)
            ai_dummy_atoms = []
            for a in rwmol.GetAtoms():
                if a.HasProp(property_name):
                    a.SetFormalCharge(a.GetIntProp(property_name))
                if a.GetSymbol() == "*":
                    ai_dummy_atoms.append(a.GetIdx())

            for ai in sorted(ai_dummy_atoms, reverse=True):
                rwmol.RemoveAtom(ai)

            ion_mols.append(rwmol.GetMol())

        return self.standardize_SMILES(
            ".".join([Chem.MolToSmiles(m) for m in ion_mols])
        )


    @cache
    def standardize_SMILES(
        self,
        SMILES: str,
        /,
        disconnect_metals: Optional[bool] = None,
        normalize: Optional[bool] = None,
        reionize: Optional[bool] = None,
        uncharge: Optional[bool] = None,
        try_assign_sterochemistry: Optional[bool] = None,
        remove_atom_mapping_number: Optional[bool] = None,
    ) -> Optional[str]:
        """
        Standardize a SMILES string representation of a molecule.

        Applies various standardization procedures to a given SMILES string, including metal disconnection,
        normalization, reionization, uncharging, stereochemistry assignment, and atom mapping number removal.

        Args:
            SMILES (str): The input SMILES string to be standardized.

            disconnect_metals (Optional[bool]): Whether to disconnect metals. Defaults to None.

            normalize (Optional[bool]): Whether to normalize the molecule. Defaults to None.

            reionize (Optional[bool]): Whether to reionize the molecule. Defaults to None.

            uncharge (Optional[bool]): Whether to uncharge the molecule. Defaults to None.

            try_assign_sterochemistry (Optional[bool]): Whether to attempt stereochemistry assignment. Defaults to None.

            remove_atom_mapping_number (Optional[bool]): Whether to remove atom mapping numbers. Defaults to None.

        Returns:
            Optional[str]: The standardized SMILES string, or None if standardization fails.

        Notes:
            - Uses caching to improve performance for repeated calls with the same input.
            - The standardization process uses the RDKit library for molecular operations.
        """
        mol = self.get_from_SMILES(SMILES)
        if mol is None:
            return None

        return Chem.MolToSmiles(
            self.standardize_mol(
                mol,
                disconnect_metals,
                normalize,
                reionize,
                uncharge,
                try_assign_sterochemistry,
                remove_atom_mapping_number,
            )
        )


    def convert_zwitterion_to_sulfynil(self, mol: Chem.Mol) -> Chem.Mol:
        """
        Converts the zwitterionic form [S+][O-] in a given RDKit molecule to the sulfynil group O=S.
        Matches are done via SMARTS, and modifications are applied directly.

        Parameters:
        mol (rdkit.Chem.Mol): The RDKit molecule object to be modified.

        Returns:
        rdkit.Chem.Mol: The modified RDKit molecule object with the zwitterionic form converted to the sulfynil group.
        """
        pattern = Chem.MolFromSmarts("[S+]-[O-]")
        matches = mol.GetSubstructMatches(pattern)

        if not matches:
            return mol  # No zwitterionic pattern found, return molecule as-is

        rw_mol = Chem.RWMol(mol)

        for match in matches:
            atom1 = match[0]
            atom2 = match[1]

            # Change bond to double
            bond = rw_mol.GetBondBetweenAtoms(atom1, atom2)
            if bond:
                bond.SetBondType(Chem.rdchem.BondType.DOUBLE)

            # Set formal charges to 0
            rw_mol.GetAtomWithIdx(atom1).SetFormalCharge(0)
            rw_mol.GetAtomWithIdx(atom2).SetFormalCharge(0)

        # Sanitize the molecule to ensure valence and aromaticity are updated
        Chem.SanitizeMol(rw_mol)
        return rw_mol.GetMol()


    def standardize_mol(
        self,
        mol: Chem.rdchem.Mol,
        /,
        disconnect_metals: Optional[bool] = None,
        normalize: Optional[bool] = None,
        reionize: Optional[bool] = None,
        uncharge: Optional[bool] = None,
        try_assign_sterochemistry: Optional[bool] = None,
        remove_atom_mapping_number: Optional[bool] = None,
        fix_rdkit_normalization_exceptions: Optional[bool] = True,
    ) -> Optional[Chem.rdchem.Mol]:
        """
        Standardize an RDKit molecule object.

        Applies various standardization procedures to a given RDKit molecule, including metal disconnection,
        normalization, reionization, uncharging, stereochemistry assignment, and atom mapping number removal.

        Args:
            mol (Chem.rdchem.Mol): The input RDKit molecule to be standardized.

            disconnect_metals (Optional[bool]): Whether to disconnect metals. Defaults to None.

            normalize (Optional[bool]): Whether to normalize the molecule. Defaults to None.

            reionize (Optional[bool]): Whether to reionize the molecule. Defaults to None.

            uncharge (Optional[bool]): Whether to uncharge the molecule. Defaults to None.

            try_assign_sterochemistry (Optional[bool]): Whether to attempt stereochemistry assignment. Defaults to None.

            remove_atom_mapping_number (Optional[bool]): Whether to remove atom mapping numbers. Defaults to None.

            fix_rdkit_normalization_exceptions (Optional[bool]): Whether to fix the normalization isues of RDKit (e.g., zwitterionic form [S+][O-] to the sulfynil group O=S). Defaults to True.

        Returns:
            Optional[Chem.rdchem.Mol]: The standardized RDKit molecule, or None if standardization fails.

        Raises:
            Warning: If reionization step cannot be performed.

        Notes:
            - If any standardization option is None, it defaults to the values set on class creation or default values.
            - For molecules with multiple fragments, each fragment is standardized separately.
            - Special handling is implemented for certain molecules (e.g., DMSO) during normalization converting the zwitterionic form [S+][O-] to the sulfynil group O=S. This is control with the fix_rdkit_normalization_exceptions flag
            - Uses RDKit's standardization tools (e.g., MetalDisconnector, Normalize, Reionizer).
        """
        if mol is None:
            return None

        if disconnect_metals is None:
            disconnect_metals = self._standardization_options.disconnect_metals

        if normalize is None:
            normalize = self._standardization_options.normalize

        if reionize is None:
            reionize = self._standardization_options.reionize

        if uncharge is None:
            uncharge = self._standardization_options.uncharge

        if try_assign_sterochemistry is None:
            try_assign_sterochemistry = (
                self._standardization_options.try_assign_sterochemistry
            )

        if remove_atom_mapping_number is None:
            remove_atom_mapping_number = (
                self._standardization_options.remove_atom_mapping_number
            )

        mol_fragments = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=False)

        if len(mol_fragments) > 1:
            all_mol_fragments = []
            for mol_fragment in mol_fragments:
                standardized_mol_fragment = self.standardize_mol(
                    mol_fragment,
                    disconnect_metals,
                    normalize,
                    reionize,
                    uncharge,
                    try_assign_sterochemistry,
                    remove_atom_mapping_number,
                )
                if standardized_mol_fragment is None:
                    return None
                all_mol_fragments.append(standardized_mol_fragment)

            standardize_mol = all_mol_fragments[0]
            for mol_fragment in all_mol_fragments[1:]:
                standardize_mol = Chem.CombineMols(standardize_mol, mol_fragment)

            return standardize_mol

        # based on MolVS https://github.com/mcs07/MolVS
        mol = copy.deepcopy(mol)

        if disconnect_metals:
            md = rdMolStandardize.MetalDisconnector()
            mol = md.Disconnect(mol)

        if normalize:
            mol = rdMolStandardize.Normalize(mol)
            # fix rdkit normalization issues
            if fix_rdkit_normalization_exceptions:
                mol = self.convert_zwitterion_to_sulfynil(mol)

        if reionize:
            reionizer = rdMolStandardize.Reionizer()
            try:
                mol = reionizer.reionize(mol)
            except:
                warnings.warn(
                    "Reionization step could not be performed. It will be skipped."
                )

        if uncharge:
            uncharger = rdMolStandardize.Uncharger()
            mol = uncharger.uncharge(mol)

        if try_assign_sterochemistry:
            Chem.AssignStereochemistry(mol, force=False, cleanIt=True)

        if remove_atom_mapping_number:
            [a.SetAtomMapNum(0) for a in mol.GetAtoms()]

        return mol


    def has_isotopes(self, mol: Chem.rdchem.Mol):
        """
        Check if the molecule contains any isotopes.

        Examines each atom in the given molecule to determine if any of them have a non-zero isotope value.

        Args:
            mol (Chem.rdchem.Mol): The input RDKit molecule to check for isotopes.

        Returns:
            bool: True if the molecule contains at least one isotope, False otherwise.

        Notes:
            - Uses RDKit's GetIsotope() function to check each atom's isotope value.
            - An isotope value of 0 indicates the most common isotope for that element.
        """
        return any([atom.GetIsotope() != 0 for atom in mol.GetAtoms()])


    def remove_isotopes(self, mol: Chem.rdchem.Mol) -> Chem.rdchem.Mol:
        """
        Remove all isotope information from the molecule.

        Sets the isotope value of all atoms in the molecule to 0, effectively removing any isotope information.

        Args:
            mol (Chem.rdchem.Mol): The input RDKit molecule from which to remove isotopes.

        Returns:
            Chem.rdchem.Mol: A new RDKit molecule with all isotope information removed and explicit hydrogens removed.

        Notes:
            - Setting an atom's isotope to 0 indicates the most common isotope for that element.
            - Modifies the input molecule in-place before returning a new molecule with explicit hydrogens removed.
            - Removing explicit hydrogens can change the molecule's representation but not its chemical identity.
        """
        for atom in mol.GetAtoms():
            atom.SetIsotope(0)
        return mol


    @cache
    def get_resonance_SMILES(self, SMILES: str) -> list[str]:
        """
        Generate resonance structures for a given molecule represented by a SMILES string.

        Takes a SMILES string and returns a list of SMILES strings representing all possible resonance structures of the molecule.

        Args:
            SMILES (str): The input SMILES string representing the molecule.

        Returns:
            list[str]: A list of SMILES strings representing the resonance structures.
            If no resonance structures are found or if the input is invalid,
            returns a list containing only the input SMILES.

        Notes:
            - Uses RDKit's `ResonanceMolSupplier` to generate resonance structures.
            - Implements a workaround for a known RDKit issue by setting an empty progress callback.
            - Handles corner cases where `ResonanceMolSupplier` might return `None` for all resonance structures.
            - Filters out any `None` results from the resonance structure generation.
            - This method is cached for performance optimization.

        Example:
            >>> resolver = MoleculeResolver()
            >>> resolver.get_resonance_SMILES("C=C-C=C")
            ['C=C-C=C', 'C=C=C-C', 'C-C=C=C']
        """
        mol = self.get_from_SMILES(SMILES)
        rms = Chem.ResonanceMolSupplier(mol)
        # the following line is a workaroung for https://github.com/rdkit/rdkit/issues/6704
        rms.SetProgressCallback(EmptyResonanceMolSupplierCallback())
        resonance_mols = list(rms)

        # This workaround is needed in very few cornercases where the
        # resonance mol suppler returns molecules that are None
        # e.g. tetrabromocobaltate(II) [Co+2]([Br-])([Br-])([Br-])([Br-])
        if all([resonance_mol is None for resonance_mol in resonance_mols]):
            return [SMILES]

        return [Chem.MolToSmiles(mol_) for mol_ in resonance_mols if mol_]
