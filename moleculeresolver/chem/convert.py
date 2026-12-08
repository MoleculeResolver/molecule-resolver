"""Conversion between RDKit molecules, SMILES, InChI, Mol files and images."""

import copy
from functools import cache
import json
from PIL import ImageFont, ImageDraw
from typing import Optional, Union
from rdkit import Chem
from rdkit.Chem import Draw
from rdkit.Chem.MolStandardize import rdMolStandardize

class ConversionMixin:
    """Mixin for MoleculeResolver: conversion between RDKit molecules, SMILES, InChI, Mol files and images."""

    @cache
    def InChI_to_SMILES(self, inchi: str) -> Optional[str]:
        """
        Convert an InChI string to a standardized SMILES string.

        Converts an InChI representation of a molecule to its standardized SMILES form.

        Args:
            inchi (str): The InChI string to convert.

        Returns:
            Optional[str]: The standardized SMILES string, or None if conversion fails.

        Notes:
            - This method is cached to improve performance for repeated calls with the same InChI.
            - Uses `get_from_InChI` to convert InChI to a molecule object.
            - Returns None if the InChI cannot be converted to a molecule.
        """
        mol = self.get_from_InChI(inchi)

        if mol is None:
            return None

        return Chem.MolToSmiles(mol)


    @cache
    def SMILES_to_InChI(self, smiles: str) -> Optional[str]:
        """
        Convert a SMILES string to an InChI string.

        Converts a SMILES (Simplified Molecular Input Line Entry System) string
        to its InChI (International Chemical Identifier) representation.

        Args:
            smiles (str): The SMILES string to convert.

        Returns:
            Optional[str]: The InChI string if conversion is successful, None otherwise.

        Notes:
            - Uses `get_from_SMILES` to create an RDKit molecule object from the SMILES.
            - This method is cached for performance optimization.
        """
        mol = self.get_from_SMILES(smiles)

        if mol is None or mol.GetNumAtoms() == 0:
            return None

        return Chem.MolToInchi(mol) or None


    @cache
    def get_from_InChI(
        self, inchi: str, addHs: Optional[bool] = False
    ) -> Optional[Chem.rdchem.Mol]:
        """
        Create an RDKit molecule object from an InChI string.

        Attempts to create an RDKit molecule object from a given InChI string,
        with options for handling hydrogens.

        Args:
            inchi (str): The InChI string to convert.
            addHs (Optional[bool]): If True, explicitly adds hydrogen atoms to the molecule. Defaults to False.

        Returns:
            Optional[Chem.rdchem.Mol]: An RDKit molecule object if conversion is successful, None otherwise.

        Notes:
            - Returns None if the input InChI is None or an empty string.
            - First attempts to create the molecule with sanitization.
            - If that fails, attempts to create the molecule without sanitization.
            - Updates the property cache of the molecule, with fallback to non-strict update.
            - Calculates the Smallest Set of Smallest Rings (SSSR) for the molecule.
            - Optionally adds explicit hydrogens based on the `addHs` parameter.
            - This method is cached for performance optimization.
        """
        if inchi is None:
            return None
        if inchi == "":
            return None

        mol = Chem.MolFromInchi(inchi)
        if mol is None:
            mol = Chem.MolFromInchi(inchi, sanitize=False)

        if mol is None:
            return None

        try:
            mol.UpdatePropertyCache()
        except Exception:
            mol.UpdatePropertyCache(strict=False)

        Chem.GetSymmSSSR(mol)

        if mol is None:
            return None

        if addHs:
            mol = Chem.AddHs(mol)

        return mol


    @cache
    def get_from_SMILES(
        self, SMILES: str, addHs: Optional[bool] = False
    ) -> Optional[Chem.rdchem.Mol]:
        """
        Create an RDKit molecule object from a SMILES string.

        Attempts to create an RDKit molecule object from a given SMILES string,
        with options for handling multiple parts and hydrogens.

        Args:
            SMILES (str): The SMILES string to convert.
            addHs (bool): If True, explicitly adds hydrogen atoms to the molecule. Defaults to False.

        Returns:
            Optional[Chem.rdchem.Mol]: An RDKit molecule object if conversion is successful, None otherwise.

        Notes:
            - Returns None if the input SMILES is None.
            - Handles multi-part SMILES strings (separated by '.') by combining them into a single molecule.
            - For single-part SMILES, attempts to create the molecule with sanitization first.
            - If sanitization fails, attempts creation without sanitization for certain elements.
            - Updates the property cache of the molecule, with fallback to non-strict update.
            - Calculates the Smallest Set of Smallest Rings (SSSR) for the molecule.
            - Optionally adds explicit hydrogens based on the `addHs` parameter.
            - This method is cached for performance optimization.
        """
        if SMILES is None:
            return None
        SMILES_parts = SMILES.split(".")

        if len(SMILES_parts) > 1:
            mol = Chem.Mol()
            for SMILES in SMILES_parts:
                mol2 = self.get_from_SMILES(SMILES, addHs)
                if mol2 is None:
                    return None
                mol = Chem.CombineMols(mol, mol2)
            try:
                mol.UpdatePropertyCache()
            except Exception:
                mol.UpdatePropertyCache(strict=False)

            Chem.GetSymmSSSR(mol)
            return mol

        mol = Chem.MolFromSmiles(SMILES)
        if mol is None:
            # for some correct SMILES the sanitization process of rdkit does not work properly
            if (
                SMILES.count("F") > 0
                or SMILES.count("Cl") > 0
                or SMILES.count("Br") > 0
                or SMILES.count("B") > 0
            ):
                mol = Chem.MolFromSmiles(SMILES, sanitize=False)
                if mol is None:
                    return None
                # only tolerate valence problems of halogens and boron (e.g. ClF3),
                # not e.g. pentavalent carbon or aromatic rings that cannot be kekulized
                tolerated_elements = {"F", "Cl", "Br", "I", "B"}
                for problem in Chem.DetectChemistryProblems(mol):
                    if (
                        problem.GetType() != "AtomValenceException"
                        or mol.GetAtomWithIdx(problem.GetAtomIdx()).GetSymbol()
                        not in tolerated_elements
                    ):
                        return None
                mol.UpdatePropertyCache(strict=False)
        else:
            mol.UpdatePropertyCache()

        if mol is None:
            return None

        if addHs:
            mol = Chem.AddHs(mol)

        Chem.GetSymmSSSR(mol)
        return mol


    def to_SMILES(
        self,
        mol: Chem.rdchem.Mol,
        isomeric: Optional[bool] = True,
        canonicalize_tautomer: Optional[bool] = False,
        remove_isotopes: Optional[bool] = False,
    ) -> str:
        """
        Convert an RDKit molecule object to a SMILES string.

        Generates a SMILES string from an RDKit molecule object, with options
        for handling isomers, tautomers, and isotopes.

        Args:
            mol (Chem.rdchem.Mol): The RDKit molecule object to convert.
            isomeric (Optional[bool]): If True, includes isomeric information in the SMILES. Defaults to True.
            canonicalize_tautomer (Optional[bool]): If True, canonicalizes the tautomer before generating SMILES. Defaults to False.
            remove_isotopes (Optional[bool]): If True, removes isotope information before generating SMILES. Defaults to False.

        Returns:
            str: The SMILES string representation of the molecule.

        Notes:
            - If `remove_isotopes` is True, uses `remove_isotopes` method to strip isotope information.
            - If `canonicalize_tautomer` is True, standardizes the tautomeric form of the molecule.
            - Uses RDKit's `MolToSmiles` function to generate the final SMILES string.
        """

        if remove_isotopes:
            mol = self.remove_isotopes(mol)

        if canonicalize_tautomer:
            mol = rdMolStandardize.CanonicalTautomer(mol)

        return Chem.MolToSmiles(mol, isomericSmiles=isomeric)


    def get_SMILES_from_Mol_format(
        self, *, molblock: Optional[str] = None, url: Optional[str] = None
    ) -> Optional[str]:
        """
        Convert a molecule from MOL format to SMILES representation.

        Takes either a MOL block string or a URL pointing to a MOL file, converts it to an RDKit molecule object
        and returns its canonical SMILES (not standardized; callers standardize later).

        Args:
            molblock (Optional[str]): A string containing the molecule information in MOL format.
            Defaults to `None`.

            url (Optional[str]): A URL pointing to a file containing the molecule information
            in MOL format. Defaults to `None`.

        Returns:
            Optional[str]: The SMILES representation of the molecule if conversion is successful,
            `None` otherwise.

        Raises:
            ValueError: If both `molblock` and `url` are `None`, or if both are provided.
            TypeError: If `molblock` or `url` is provided but is not a string.

        Notes:
            - Either `molblock` or `url` must be provided, but not both.
            - If a URL is provided, the method will attempt to fetch the MOL data from it.
            - Includes a fix for potential issues in the MOL block format.
            - If the initial conversion fails, it attempts to create the molecule without sanitization.
            - Returns None for an empty or unparsable MOL block.
            - Uses RDKit for molecule manipulation and conversion.
        """
        if molblock is None and url is None:
            raise ValueError("molblock and url cannot both be None.")
        if molblock:
            if url is not None:
                raise ValueError("molblock and url cannot both be given.")
            if not isinstance(molblock, str):
                raise TypeError("molblock must be a string.")

        if url:
            if molblock is not None:
                raise ValueError("molblock and url cannot both be given.")
            if not isinstance(url, str):
                raise TypeError("url must be a string.")
            molblock = self._resilient_request(url)
            if molblock is None:
                return None

        # https://github.com/rdkit/rdkit/issues/1361
        def fix_MolBlock(mol_block):
            parts = mol_block.split("\n")
            if len(parts) < 4 or not parts[3].strip():
                return mol_block  # no counts line, RDKit will reject it
            count_line = parts[3].replace("v2000", "V2000").replace("v3000", "V3000")

            change_was_made = True

            ending = ""
            if count_line[-1] == "\r":
                ending = "\r"
                count_line = count_line.rstrip()

            while change_was_made:
                change_was_made = False
                three_digit_blocks = [
                    count_line[i : i + 3] for i in range(0, len(count_line), 3)
                ]

                for i_block, three_digit_block in enumerate(three_digit_blocks):
                    if three_digit_block != "   " and three_digit_block[-1] == " ":
                        count_line = (
                            count_line[: i_block * 3] + " " + count_line[i_block * 3 :]
                        )
                        change_was_made = True
                        break

            parts[3] = count_line + ending

            return "\n".join(parts)

        if not molblock:
            return None
        molblock = fix_MolBlock(molblock)
        mol = Chem.MolFromMolBlock(molblock)
        if not mol:
            mol = Chem.MolFromMolBlock(molblock, sanitize=False)
        if not mol:
            return None

        return Chem.MolToSmiles(mol)


    def get_SMILES_from_image_file(
        self,
        image_path: str,
        engines_order: Optional[list[str]] = ["osra", "molvec", "imago"],
        mode: Optional[str] = "single",
    ) -> Union[str, list[str]]:
        """
        Extract SMILES representation from a chemical structure image file.

        Uses multiple optical structure recognition engines to convert a chemical structure image into a SMILES string.

        Args:
            image_path (str): The file path to the image containing the chemical structure.

            engines_order (Optional[list[str]]): The order in which to try different recognition engines.
            Defaults to `["osra", "molvec", "imago"]`.

            mode (Optional[str]): The extraction mode. Can be either `"single"` (return first successful result)
                or `"all"` (return results from all successful engines). Defaults to `"single"`.

        Returns:
            Union[str, list[str]]: The SMILES representation of the chemical structure.
            If mode is `"single"`, returns the first successful SMILES string.
            If mode is `"all"`, returns a list of all successful SMILES strings.

        Raises:
            ValueError: If an invalid mode is specified.

        Notes:
            - **This function will throw an error if the services are offline.**
            - Attempts to use the specified engines in the given order.
            - OSRA is typically the most effective engine and is set as the default first choice.
            - Uses the `molvec.ncats.io` API for structure recognition.
            - If an engine successfully recognizes the structure, the result is converted to SMILES.
            - In `"single"` mode, the method stops after the first successful recognition.
            - Final SMILES strings are standardized before being returned.
            - If no engines successfully recognize the structure, an empty string or list is returned.
        """
        raise ConnectionError(
            "Unfortunately, the service has been offline for some time."
        )
        # usually OSRA works best, this is why it is left as default
        if mode not in ["single", "all"]:
            raise ValueError("The modes single and all are allowed.")

        SMILES = []

        with open(image_path, "rb") as handle:
            try:
                response_text = self._resilient_request(
                    "https://molvec.ncats.io/all",
                    {"data": handle.read()},
                    request_type="post",
                )

                data = json.loads(response_text)
                for engine in engines_order:
                    if data[engine]["status"].lower() in ["success", "cached"]:
                        temp_SMILES = self.get_SMILES_from_Mol_format(
                            molblock=data[engine]["molfile"]
                        )
                        if temp_SMILES is not None:
                            SMILES.append(temp_SMILES)
                            if mode == "single":
                                break
            except Exception:
                pass

        if mode == "single" and len(SMILES) > 0:
            SMILES = SMILES[0]

        SMILES = self.standardize_SMILES(SMILES)

        return SMILES


    def show_mol_and_pause(
        self,
        mol: Chem.rdchem.Mol,
        name: Optional[str] = None,
        size: Optional[tuple[int, int]] = (1000, 1000),
    ) -> None:
        """
        Display a molecule image with additional information and pause execution.

        Generates an image of the molecule, adds title information including the molecule's name (if provided)
        and formal charge, and displays the image.

        Args:
            mol (Chem.rdchem.Mol): The RDKit molecule object to be displayed.

            name (Optional[str]): The name of the molecule to be displayed in the title.
            If `None`, only the charge is shown. Defaults to `None`.

            size (Optional[tuple[int, int]]): The size of the output image in pixels (width, height).
            Defaults to `(1000, 1000)`.

        Notes:
            - Adjusts drawing options based on the image size for optimal visualization.
            - The formal charge of the molecule is always displayed in the title.
            - The image is displayed using the default image viewer of the system.
            - Execution is paused after displaying the image (implicit in `img.show()`).
            - Uses RDKit's `Draw` module for molecule rendering.
            - The title is added to the image using the PIL (Python Imaging Library) module.
            - The font size for atom labels and other drawing options are scaled based on the image size.
        """
        size = size or (1000, 1000)
        img = Draw.MolToImage(mol, size=size)

        title = "formula: " + self.to_hill_formula(mol)
        title += "\ncharge: " + str(Chem.rdmolops.GetFormalCharge(mol))
        if name is not None:
            title = "name: " + name + "\n" + title

        draw = ImageDraw.Draw(img)
        s = max(int(size[1] / 30), 10)
        try:
            fnt = ImageFont.truetype("arial.ttf", size=s)
        except Exception:
            fnt = ImageFont.load_default()

        draw.multiline_text((10, 10), title, font=fnt, fill=(0, 0, 0, 255))
        img.show()


    def save_mol_to_PNG(
        self,
        mol: Chem.rdchem.Mol,
        filename: str,
        atom_infos: Optional[list] = None,
        atom_infos_format_string: Optional[str] = "%.3f",
        size: Optional[tuple[int, int]] = (1000, 1000),
    ) -> None:
        """
        Save a molecule image to a PNG file with optional atom information.

        Generates an image of the molecule, optionally adds atom-specific information, and saves it as a PNG file.

        Args:
            mol (Chem.rdchem.Mol): The RDKit molecule object to be saved.

            filename (str): The path and name of the file where the image will be saved.

            atom_infos (Optional[list]): A list of values to be displayed for each atom.
            If provided, must have the same length as the number of atoms in the molecule.
            Defaults to `None`.

            atom_infos_format_string (Optional[str]): The format string to use when converting
            `atom_infos` values to strings. Defaults to `"%.3f"`.

            size (Optional[tuple[int, int]]): The size of the output image in pixels (width, height).
            Defaults to `(1000, 1000)`.

        Notes:
            - If `atom_infos` is provided, each atom in the molecule will be annotated with the corresponding value.
            - Creates a deep copy of the molecule to avoid modifying the original.
            - Atom annotations are added as `'atomNote'` properties to each atom.
            - The image is saved in PNG format using RDKit's `MolToFile` function.
            - Uses RDKit's `Draw` module for molecule rendering.
            - If `atom_infos` is provided but doesn't match the number of atoms, it may lead to unexpected results.
        """
        size = size or (1000, 1000)

        new_mol = copy.deepcopy(mol)

        if atom_infos is not None:
            if len(atom_infos) != new_mol.GetNumAtoms():
                raise ValueError(
                    f"atom_infos length ({len(atom_infos)}) != num atoms ({new_mol.GetNumAtoms()})"
                )
            fmt = atom_infos_format_string or "%.3f"
            for i, atom in enumerate(new_mol.GetAtoms()):
                atom.SetProp("atomNote", fmt % atom_infos[i])

        Draw.MolToFile(new_mol, filename, size=size)
