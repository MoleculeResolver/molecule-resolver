"""Cleaning of chemical names, synonyms, CAS lists and HTML snippets."""

import collections
from functools import cache
import html
from typing import Optional, Union
import unicodedata
import regex

from moleculeresolver.chem.name_claims import label_notation_variants

class NamesMixin:
    """Mixin for MoleculeResolver: cleaning of chemical names, synonyms, CAS lists and HTML snippets."""

    def replace_non_printable_characters(self, string_input: str) -> str:
        """
        Replaces all non-printable characters from the given string.

        This function replaces different white space types by a simple white space,
        then it iterates through each character in the input string and
        keeps only the printable characters, effectively removing any non-printable
        characters such as control characters or certain Unicode characters.

        Args:
            string (str): The input string to be processed.

        Returns:
            str: A new string containing only the printable characters from the input.
        """
        string_input = regex.sub(r"[\s\u200B\u2060\uFEFF]+", " ", string_input)
        return "".join([c for c in string_input if c.isprintable()])


    @cache
    def clean_chemical_name(
        self,
        chemical_name: str,
        spell_out_greek_characters: Optional[bool] = False,
        replace_non_printable_characters: Optional[bool] = True,
        unescape_html: Optional[bool] = True,
        normalize: Optional[bool] = True,
        tighten_commas: Optional[bool] = True,
        collapse_spaces: Optional[bool] = True,
        for_filename: Optional[bool] = False,
    ) -> str:
        """
        Clean and standardize a chemical name string.

        Processes a chemical name to standardize its format, remove unwanted
        characters, and optionally convert special characters or prepare it for use in filenames.

        Args:
            chemical_name (str): The chemical name to be cleaned.

            normalize (Optional[bool]): If True, normalizes Unicode characters. Defaults to True.

            unescape_html (Optional[bool]): If True, unescapes HTML entities. Defaults to True.

            spell_out_greek_characters (Optional[bool]): If True, replaces Greek letters with
            their spelled-out names. Defaults to False.

            for_filename (Optional[bool]): If True, prepares the name for use as a filename
            by removing non-alphanumeric characters. Defaults to False.

        Returns:
            str: The cleaned and standardized chemical name.

        Notes:
            - Strips leading and trailing whitespace from the input.
            - Replaces various special characters with standardized alternatives.
            - Optionally unescapes HTML entities (e.g., '&#x27;' to "'").
            - Can spell out Greek letters (e.g., 'α' to 'alpha').
            - Normalizes Unicode characters to their closest ASCII representation if normalize is True.
            - When preparing for filenames, removes all non-alphanumeric characters and converts to lowercase.
            - This method is cached for performance optimization.

        Example:
            >>> clean_chemical_name("α-Pinene", spell_out_greek_characters=True)
            'alpha-Pinene'
            >>> clean_chemical_name("Sodium chloride, ≥99%", for_filename=True)
            'sodiumchloride99'
        """

        chemical_name = chemical_name.strip()

        greek_letters = [
            "α",
            "β",
            "γ",
            "δ",
            "ε",
            "ϵ",
            "ζ",
            "η",
            "θ",
            "ι",
            "κ",
            "λ",
            "μ",
            "ν",
            "ξ",
            "ο",
            "π",
            "ρ",
            "σ",
            "τ",
            "υ",
            "φ",
            "χ",
            "ψ",
            "ω",
            "Α",
            "Β",
            "Γ",
            "Δ",
            "Ε",
            "Ζ",
            "Η",
            "Θ",
            "Ι",
            "Κ",
            "Λ",
            "Μ",
            "Ν",
            "Ξ",
            "Ο",
            "Π",
            "Ρ",
            "Σ",
            "Τ",
            "Υ",
            "Φ",
            "Χ",
            "Ψ",
            "Ω",
            "µ",
            "∆",
        ]
        spelled_out_versions = [
            "alpha",
            "beta",
            "gamma",
            "delta",
            "epsilon",
            "epsilon",
            "zeta",
            "eta",
            "theta",
            "iota",
            "kappa",
            "lambda",
            "mu",
            "nu",
            "xi",
            "omicron",
            "pi",
            "rho",
            "sigma",
            "tau",
            "upsilon",
            "phi",
            "chi",
            "psi",
            "omega",
            "alpha",
            "beta",
            "gamma",
            "delta",
            "epsilon",
            "zeta",
            "eta",
            "theta",
            "iota",
            "kappa",
            "lambda",
            "mu",
            "nu",
            "xi",
            "omicron",
            "pi",
            "rho",
            "sigma",
            "tau",
            "upsilon",
            "phi",
            "chi",
            "psi",
            "omega",
            "mu",
            "delta",
        ]

        map_to_replace = [
            ("’", "'"),
            ("′", "'"),
            ("‘", "'"),
            ("±", "+-"),
            ("→", "-->"),
            ("≥", ">="),
            ("≤", "<="),
            ("·", "."),
            ("#", "no. "),
            ("«", ""),
            ("»", ""),
        ]

        if spell_out_greek_characters:
            for greek_letter, spelled_out_version in zip(
                greek_letters, spelled_out_versions, strict=True
            ):
                map_to_replace.append((greek_letter, spelled_out_version))

        # unescape first, so escaped non-printables such as &#8203; are removed as well
        if unescape_html:
            chemical_name = html.unescape(chemical_name)

        if replace_non_printable_characters:
            chemical_name = self.replace_non_printable_characters(chemical_name)

        if normalize:
            nfkd_form = unicodedata.normalize("NFKD", chemical_name)
            chemical_name = "".join(
                [c for c in nfkd_form if not unicodedata.combining(c)]
            )

        def replace_found_group(match):
            group_index_to_replace = 1 if match.group(1) else 2
            group_to_replace = match.group(group_index_to_replace).replace(", ", ",")
            return match.group(0).replace(
                match.group(group_index_to_replace), group_to_replace
            )

        if tighten_commas:
            for pattern in [
                self.tighten_commas_on_N_regex_compiled
            ] + self.tighten_commas_on_enclosed_numbers_regex_compiled_list:
                chemical_name = pattern.sub(
                    lambda match: match.group(0).replace(", ", ","), chemical_name
                )

            chemical_name = (
                self.tighten_commas_at_the_beginning_of_the_name_regex_compiled.sub(
                    replace_found_group, chemical_name
                )
            )

        for old, new in map_to_replace:
            chemical_name = chemical_name.replace(old, new)

        if collapse_spaces:
            chemical_name = regex.sub(r"\s+", " ", chemical_name)

        if for_filename:
            chemical_name = regex.sub(r"[^\w\s]", "", chemical_name.lower())
            chemical_name = chemical_name.encode("ascii", "ignore").decode("ascii")
            chemical_name = regex.sub(r"\s+", "", chemical_name)

        return chemical_name.strip()


    def filter_and_sort_synonyms(
        self,
        synonyms: list[str],
        number_of_synonyms_to_take: Optional[int] = 5,
        strict: Optional[bool] = False,
    ) -> list[str]:
        """
        Filter and sort a list of synonyms based on various criteria.

        Processes a list of synonyms, applying filters to remove unwanted entries
        and sorting the results to return the most relevant synonyms.

        Args:
            synonyms (list[str]): A list of synonym strings to process.

            number_of_synonyms_to_take (Optional[int]): The maximum number of synonyms to return.
            Defaults to 5.

            strict (Optional[bool]): If True, returns an empty list when no synonyms pass the
            filters. If False, returns the first given synonym when none pass the filters.
            Defaults to False.

        Returns:
            list[str]: A list of filtered and sorted synonyms, with a maximum length of
            `number_of_synonyms_to_take`.

        Notes:
            - Synonyms are split on '|' characters and each part is processed separately.
            - Various heuristics are applied to filter out unwanted synonyms, including:
                * Rejecting synonyms containing specific tokens (e.g., "SCHEMBL", "AKOS", etc.)
                * Filtering based on character case and specific regex patterns.
            - Attempts to standardize the format of certain types of synonyms.
            - If no synonyms pass the filters and `strict` is False, returns the first given
              (non-empty) synonym, or an empty list if there is none.
        """
        # heuristics used here are mainly to remove synonyms from pubchem
        synonyms = [
            self.replace_non_printable_characters(synonym.strip())
            for synonym in synonyms
            if synonym is not None
        ]
        if len(synonyms) == 0:
            return []

        temp = []
        for synonym in synonyms:
            temp.extend(synonym.split("|"))

        synonyms_taken = []
        for synonym in temp:
            if synonym is None:
                continue

            synonym = synonym.strip()
            if len(synonym) == 0:
                continue

            if synonym is not None:
                # typical tokens to be rejected
                tokens = [
                    "SCHEMBL",
                    "AKOS",
                    "MFCD",
                    "AKOS",
                    "CYPHOS",
                    "DTXSID",
                    "UNII",
                    "NSC",
                    "DSSTox",
                    "FLUKA",
                    "ACMC",
                    "%",
                    "(at)",
                    "SIGMA",
                    "ALDRICH",
                    "RIEDEL",
                    "SIAL",
                ]
                n_tokens_found = sum([synonym.lower().count(t.lower()) for t in tokens])
                if n_tokens_found > 0:
                    continue

                if not synonym[-1].isalpha() and synonym[-1] != "-":
                    continue

                # if completely uppercase convert to lower
                if synonym.isupper():
                    synonym = synonym.lower()

                ratio_uppercase_letters = sum(1 for c in synonym if c.isupper()) / len(
                    synonym
                )

                if ratio_uppercase_letters < 0.5:
                    match = regex.match(
                        self.CAS_regex_with_groups, synonym
                    )  # filter CAS numbers
                    # filter names with 3 consecutive numbers or containing some keywords
                    match2 = regex.search(
                        r"\d{3}|\bin\b|\bC\d+\s*\-\s*C?\d+\b|\bInChI=\b|\bgrade\b|\bsolution\b|\bstandard\b|\bstabilized\b|\bdimer\b|\bfor\b|\btablet\b|\btotal\b|\bcode\b|\bNo\.\b|\banhydrous\b",
                        synonym,
                        regex.IGNORECASE,
                    )
                    if not match and not match2:
                        synonym = synonym.replace("<em>", "").replace(
                            "</em>", ""
                        )  # replace(';', ', ')

                        temp_synonym = synonym.split(", ")
                        if len(temp_synonym) > 1:
                            n_parts_ending_in_hyphen = 0
                            for i, part in enumerate(temp_synonym):
                                if i == 0:
                                    continue
                                if part.endswith("-"):
                                    n_parts_ending_in_hyphen += 1
                            if n_parts_ending_in_hyphen == len(temp_synonym) - 1:
                                temp_synonym.reverse()
                                synonym = "".join(temp_synonym)

                        synonyms_taken.append(synonym)

        final_synonyms_taken = self.take_most_common(
            synonyms_taken, number_of_synonyms_to_take
        )

        if len(final_synonyms_taken) == 0 and not strict:
            # fall back to the first name given, split on pipes as the cache does not
            # allow them in synonyms
            given_names = [s.strip() for s in temp if s and s.strip()]
            final_synonyms_taken = given_names[:1]

        return final_synonyms_taken


    def expand_name_heuristically(
        self,
        name: Union[str, list[str]],
        prefixes_to_delete: Optional[list[str]] = None,
        suffixes_to_use_as_prefix: Optional[list[str]] = None,
        suffixes_to_delete: Optional[list[str]] = None,
        parts_to_delete: Optional[list[str]] = None,
        maps_to_replace: Optional[dict[str, str]] = None,
    ) -> str:
        """
        Expand and standardize a chemical name using various heuristics.

        Applies a series of transformations to standardize and potentially
        expand a given chemical name.

        Args:
            name (str): The chemical name to process.

            prefixes_to_delete (Optional[list[str]]): Prefixes to remove from the name.

            suffixes_to_use_as_prefix (Optional[list[str]]): Suffixes to move to the
            beginning of the name as prefixes.

            suffixes_to_delete (Optional[list[str]]): Suffixes to remove from the name.

            parts_to_delete (Optional[list[str]]): Specific parts to remove from the name.

            maps_to_replace (Optional[dict[str, str]]): A dictionary of string replacements
            to apply to the name.

        Returns:
            str: The processed chemical name after applying all specified transformations.

        Notes:
            - Unescapes HTML entities in the name.
            - Handles various formatting issues, such as reversing comma-separated parts.
            - Default lists are provided for prefixes, suffixes, and parts to delete if not specified.
            - Applies a series of regex-based transformations to standardize the name format.
            - Special handling is implemented for stereochemistry indicators (e.g., cis/trans, E/Z).
        """
        if isinstance(name, list):
            return [
                self.expand_name_heuristically(
                    v,
                    prefixes_to_delete,
                    suffixes_to_use_as_prefix,
                    suffixes_to_delete,
                    parts_to_delete,
                    maps_to_replace,
                )
                for v in name
            ]
        name = self.replace_non_printable_characters(name.strip())
        original_name = name
        names = [original_name]
        name = html.unescape(name)

        # an isotopic label in prefix or bracket notation (d3-atropine,
        # (2H3)atropine, [2H9]-caffeine) is tried in the suffix notation
        # registries use (atropine-d3) before any variant that drops it
        for variant in label_notation_variants(name):
            if variant not in names:
                names.append(variant)

        name_without_html_tags = self.html_tag_regex_compiled.sub("", name)
        if name != name_without_html_tags:
            if "()" not in name_without_html_tags:
                name = name_without_html_tags
                names.append(name_without_html_tags)

        # eliminate trailing wrong apostrophe or prime, double prime
        name = regex.sub(r"(?<!\d)([\"′″'‘’]+)$", "", name).strip()

        temp_name = name
        # sometimes names are like this 2,6,10-Trimethyldodecane (Farnesane)
        m = regex.match(r"(.*?) \((\w*)\)$", name)
        if m:
            temp_name = m.group(1).strip()
            names.append(temp_name)
            names.append(m.group(2).strip())

        # add
        # acid, alskjdalskjd acid
        # amine,N,N-  amine
        # delete empty spaces in some places 2, 3-dimethil
        # α -> alpha
        # β -> beta   (dl)

        name_parts = name.split(", ")
        if len(name_parts) > 1:
            n_parts_ending_in_hyphen = 0
            for i, part in enumerate(name_parts):
                if i == 0 and part.endswith("-"):
                    break
                elif part.endswith("-"):
                    n_parts_ending_in_hyphen += 1
            if n_parts_ending_in_hyphen == 0:
                name_parts.reverse()
                names.append(" ".join(name_parts))
            elif n_parts_ending_in_hyphen == len(name_parts) - 1:
                name_parts.reverse()
                names.append("".join(name_parts))

        if prefixes_to_delete is None:
            prefixes_to_delete = [
                r"±",
                r"\+\,-",
                r"\+/-",
                r"\+-",
                r"\.\+\,-\.",
                r"\.\+/-\.",
                r"\.\+-\.",
                r"(dl)",
                r"DL",
                r"RS",
                r"\(<\+\->\)\-",
                r"\(2H\d+\)",
                r"\[2H\d+\]",
                r"[Nn]-",
            ]

        if suffixes_to_delete is None:
            suffixes_to_delete = [
                r"mixed isomers",
                r"(mixed isomers)",
                r"and isomers",
                r", isomers",
                r"isomers",
                r"tautomers",
                r"dl and meso",
                r"±",
                r"\+\,-",
                r"\+/-",
                r"\+-",
                r"\.\+\,-\.",
                r"\.\+/-\.",
                r"\.\+-\.",
                r"cis and trans",
                r"; (cis+trans)",
                r", endo and exo",
                r"-d2",
            ]

        if suffixes_to_use_as_prefix is None:
            suffixes_to_use_as_prefix = ["R", "S"]

        if parts_to_delete is None:
            parts_to_delete = ["±"]

        if maps_to_replace is None:
            maps_to_replace = [
                [r"([a-zA-Z]{2,})-([a-zA-Z]{2,})", r"\1\2"],
                [r"trans(-\d+-[a-z]{3,}ene)\b", r"(E)\1"],
                [r"trans(-\d+-[a-z]{3,}ene)\b", r"E\1"],
                [r"cis(-\d+-[a-z]{3,}ene)\b", r"(Z)\1"],
                [r"cis(-\d+-[a-z]{3,}ene)\b", r"Z\1"],
                [r"(.*)(\((?:Z|E)\)-)(.*)", r"\2\1\3"],
                [r"«|»", r""],
                [r"- -", "-"],
                [r"flouro", r"fluoro"],
                [r"-[Nn]-", r"-"],
                [r"([A-Za-z]{2,}),([A-Za-z]{2,})", r"\1, \2"],
                [r"′", r"'"],
                [r"″", r"''"],
                [r"[\[\]]", lambda match: "(" if match.group(0) == "[" else ")"],
            ]

        new_name = name
        for prefix in prefixes_to_delete:
            m = regex.match(rf"\s*\(?\s*{prefix}\s*\)?\s*-?(.*)$", new_name)
            if m:
                new_name = m.group(1)

        for suffix in suffixes_to_delete:
            m = regex.match(rf"(.*)[;,]+\s*\(?\s*{suffix}\s*\)?\s*-?\s*$", new_name)
            if m:
                new_name = m.group(1)

        if new_name not in names:
            names.append(new_name)

        for suffix in suffixes_to_use_as_prefix:
            m = regex.match(rf"(.*)[;,]*\s+\(?\s*{suffix}\s*\)?\s*-?\s*$", new_name)
            if m:
                new_name = f"({suffix})-{m.group(1)}"
                if new_name not in names:
                    names.append(new_name)

        for part in parts_to_delete:
            for temporary_name in names:
                new_name = regex.sub(
                    rf"([;, ]*\(?\s*{part}\s*\)?\s*-?)", "", temporary_name
                )
                if new_name not in names:
                    names.append(new_name)

        if isinstance(maps_to_replace, dict):
            maps_to_replace = list(maps_to_replace.items())

        for temporary_name in names:
            for pattern, replacement in maps_to_replace:
                ms = regex.findall(pattern, temporary_name)
                if ms:
                    if all(
                        [
                            v not in ms[0]
                            for v in [
                                "trans",
                                "cis",
                                "alpha",
                                "beta",
                                "tert",
                                "sec",
                                "gamma",
                                "erythro",
                                "threo",
                            ]
                        ]
                    ):
                        new_name = regex.sub(pattern, replacement, temporary_name)
                        if new_name not in names:
                            names.append(new_name)

        if names[0] != original_name:
            if original_name in names:
                names.remove(original_name)
            names.insert(0, original_name)
        return names


    def filter_and_sort_CAS(self, synonyms: list[str]) -> list[str]:
        """
        Filter and sort CAS (Chemical Abstracts Service) registry numbers from a list of synonyms.

        Processes a list of synonyms to extract valid CAS registry numbers,
        remove duplicates, and sort them based on frequency and heuristic approach.

        Args:
            synonyms (list[str]): A list of strings that may contain CAS registry numbers.

        Returns:
            list[str]: A list of unique, valid CAS registry numbers, sorted by frequency
            and heuristic rules. If no valid CAS numbers are found, returns an empty list.

        Notes:
            - CAS numbers are validated using the `is_valid_CAS` method.
            - Duplicate CAS numbers are removed, keeping only unique entries.
            - If all CAS numbers in the input are identical, only one is returned.
            - If multiple unique CAS numbers are found with equal frequency:
              They are sorted based on the numeric value of their first segment.
              The CAS number with the lowest first segment is returned first.
            - If CAS numbers have different frequencies, they are sorted by frequency
              (most common first).
            - Whitespace is stripped from each synonym before processing.
        """
        CAS_rns = []

        if synonyms is not None:
            for synonym in synonyms:
                if synonym:
                    synonym = synonym.strip()
                    if self.is_valid_CAS(synonym):
                        CAS_rns.append(synonym)

        if not CAS_rns:
            return CAS_rns

        counter = collections.Counter(CAS_rns)

        # if all CAS provided are the same, use the first one
        if len(counter) == 1:
            return [CAS_rns[0]]

        # if all CAS provided are as likely as the other use heuristic approach:
        # in my experience the CAS with the lowest first number is mostly the correct one.
        if all([v == 1 for v in counter.values()]):
            CAS_rns = sorted(CAS_rns, key=lambda CAS: int(CAS.split("-")[0]))
            return [CAS_rns[0]]

        return [counter.most_common()[0][0]]


    def normalize_html(self, html_code: str) -> str:
        """
        Normalize HTML content.

        This method is a placeholder for HTML normalization logic.

        Args:
            html_code (str): The HTML content to normalize.

        Returns:
            str: The normalized HTML content.

        Notes:
            - Currently not implemented.
        """
        html_code = regex.sub(r"\s+", " ", html_code)
        html_code = html_code.replace("&nbsp;", " ")
        html_code = regex.sub(r"\s+", " ", html_code)
        return html_code


    def parse_items_from_html(
        self,
        html_code: str,
        split_tag: str,
        properties_regex: list[tuple[str, str, list[int]]],
        property_indices_required: Optional[list[int]] = None,
    ) -> list[list]:
        """
        Parse and extract items from HTML content based on specified regex patterns.

        Splits the HTML content, applies regex patterns to extract properties, and returns a list of items that meet the specified requirements.

        Args:
            html_code (str): The HTML content to parse.

            split_tag (str): The HTML tag used to split the content into parts.
            If empty, the entire HTML is treated as one part.

            properties_regex (list[tuple[str, str, list[int]]]): A list of tuples, each containing:

                - `source_type` (str): `'html'` or `'text'` to indicate where to apply the regex.
                - `property_regex` (str): The regex pattern to extract the property.
                - `allowed_match_number` (list[int]): A list of allowed numbers of matches for the regex.

            property_indices_required (Optional[list[int]]): Indices of properties that must be non-`None` for an item to be included in the result. Defaults to `None`.

        Returns:
            list[list]: A list of items, where each item is a list of extracted properties.

        Raises:
            RuntimeError: If the number of regex matches doesn't fall within the allowed range for any property.

        Notes:
            - First normalizes the HTML using the `normalize_html` method.

            - Splits the HTML based on the provided `split_tag`.

            - For each part, applies the regex patterns to extract properties.

            - Items are only included in the result if they meet the requirements specified by
              `property_indices_required`.

            - HTMLparser was thought of here, but IMHO it is way too complicated to match the correct
              opening and closing tags with the python std library. I did not want to depend on
              beautifulsoup at the beginning, but it is a dependency that I am willing to add in the
              future. The following code is a simple and quick solution that works for the time being.

        """
        html_code = self.normalize_html(html_code)

        if split_tag:
            html_parts = html_code.split(split_tag)[1:]
        else:
            html_parts = [html_code]

        all_items = []
        for html_part in html_parts:
            text_part = regex.sub(r"<.*?>", "", html_part)
            text_part = regex.sub(r"\s+", " ", text_part)
            item = []
            for source_type, property_regex, allowed_match_number in properties_regex:
                source = html_part if source_type == "html" else text_part
                property_matches = regex.findall(property_regex, source)
                if allowed_match_number:
                    if len(property_matches) not in allowed_match_number:
                        raise RuntimeError(
                            "The webpage either changed its format or the regex is picking up something unwanted."
                        )
                value = property_matches[0].strip() if property_matches else None
                item.append(value)

            add_item = True  # no required properties: keep every item
            if property_indices_required:
                add_item = all(
                    [
                        item[property_index] is not None
                        for property_index in property_indices_required
                    ]
                )

            if add_item:
                all_items.append(item)

        return all_items
