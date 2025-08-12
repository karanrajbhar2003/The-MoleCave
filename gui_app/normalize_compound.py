import argparse
import requests
import urllib.parse
from typing import Union
from rdkit import Chem
from rdkit.Chem import AllChem, Draw
from rdkit.Chem import rdMolDescriptors
from molvs import standardize_smiles
import urllib3
import json
import logging
from rdkit.Chem.Draw import MolDraw2DSVG # Import MolDraw2DSVG
from bs4 import BeautifulSoup # Import BeautifulSoup

# Configure logging for this module
logger = logging.getLogger(__name__)
logger.setLevel(logging.DEBUG)

urllib3.disable_warnings(urllib3.exceptions.InsecureRequestWarning)

# --- PubChem API Functions ---

def get_cid_from_pubchem(identifier: str) -> Union[str, None]:
    try:
        encoded_identifier = urllib.parse.quote(identifier)
        response = requests.get(
            f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{encoded_identifier}/cids/JSON",
            verify=False
        )
        if response.status_code == 200:
            data = response.json()
            return data['IdentifierList']['CID'][0]
        else:
            logger.debug(f"PubChem CID API failed for {identifier}: {response.status_code} - {response.text}")
    except (requests.exceptions.RequestException, KeyError) as e:
        logger.error(f"Exception in get_cid_from_pubchem for {identifier}: {e}")
    return None

def get_cid_from_inchikey(inchikey: str) -> Union[str, None]:
    try:
        response = requests.get(
            f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/inchikey/{inchikey}/cids/JSON",
            verify=False
        )
        if response.status_code == 200:
            data = response.json()
            return data['IdentifierList']['CID'][0]
        else:
            logger.debug(f"PubChem CID from InChIKey API failed for {inchikey}: {response.status_code} - {response.text}")
    except (requests.exceptions.RequestException, KeyError) as e:
        logger.error(f"Exception in get_cid_from_inchikey for {inchikey}: {e}")
    return None

def get_smiles_from_pubchem(cid: str) -> Union[str, None]:
    try:
        response = requests.get(
            f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/CanonicalSMILES,ConnectivitySMILES/JSON",
            verify=False
        )
        if response.status_code == 200:
            data = response.json()
            properties = data['PropertyTable']['Properties'][0]
            if 'CanonicalSMILES' in properties:
                return properties['CanonicalSMILES']
            elif 'ConnectivitySMILES' in properties:
                return properties['ConnectivitySMILES']
        else:
            logger.debug(f"PubChem SMILES API failed for CID {cid}: {response.status_code} - {response.text}")
    except (requests.exceptions.RequestException, KeyError) as e:
        logger.error(f"Exception in get_smiles_from_pubchem for CID {cid}: {e}")
    return None

def get_names_from_pubchem(cid: str) -> dict:
    iupac_name = None
    common_name = None
    try:
        response = requests.get(
            f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/synonyms/JSON",
            verify=False
        )
        if response.status_code == 200:
            data = response.json()
            synonyms = data['InformationList']['Information'][0]['Synonym']
            if synonyms:
                common_name = synonyms[0]
        else:
            logger.debug(f"PubChem Synonyms API failed for CID {cid}: {response.status_code} - {response.text}")

        response_iupac = requests.get(
            f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/IUPACName/JSON",
            verify=False
        )
        if response_iupac.status_code == 200:
            data_iupac = response_iupac.json()
            iupac_name = data_iupac['PropertyTable']['Properties'][0]['IUPACName']
        else:
            logger.debug(f"PubChem IUPAC API failed for CID {cid}: {response_iupac.status_code} - {response_iupac.text}")
    except (requests.exceptions.RequestException, KeyError) as e:
        logger.error(f"Exception in get_names_from_pubchem for CID {cid}: {e}")
    return {"iupac_name": iupac_name, "common_name": common_name}

def generate_2d_structure_svg(smiles: str) -> Union[str, None]:
    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol:
            drawer = MolDraw2DSVG(300, 300)
            drawer.drawOptions().addStereoAnnotation = True
            drawer.drawOptions().addAtomIndices = False
            drawer.DrawMolecule(mol)
            drawer.FinishDrawing()
            return drawer.GetDrawingText()
    except Exception as e:
        logger.error(f"Error generating 2D structure SVG for SMILES {smiles}: {e}")
    return None

# --- ChEMBL API Functions ---

def get_smiles_from_chembl(identifier: str) -> Union[str, None]:
    try:
        search_url = f"https://www.ebi.ac.uk/chembl/api/data/molecule.json?molecule_synonyms__molecule_synonym__iexact={urllib.parse.quote(identifier)}"
        response = requests.get(search_url, verify=False)
        if response.status_code == 200:
            data = response.json()
            if data and 'molecules' in data and len(data['molecules']) > 0:
                molecule = data['molecules'][0]
                if (
                    'molecule_structures' in molecule
                    and molecule['molecule_structures'] is not None
                    and 'canonical_smiles' in molecule['molecule_structures']
                ):
                    return molecule['molecule_structures']['canonical_smiles']
            else:
                logger.debug(f"ChEMBL API returned no molecules for {identifier}")
        else:
            logger.debug(f"ChEMBL API failed for {identifier}: {response.status_code} - {response.text}")
    except (requests.exceptions.RequestException, KeyError) as e:
        logger.error(f"Exception in get_smiles_from_chembl for {identifier}: {e}")
    return None

# --- DrugBank Functions ---

def get_drugbank_url_from_name(name: str) -> Union[str, None]:
    try:
        search_url = f"https://go.drugbank.com/drugs?query={urllib.parse.quote(name)}"
        logger.debug(f"DrugBank search URL: {search_url}")
        response = requests.get(search_url, verify=False)
        logger.debug(f"DrugBank search status code for {name}: {response.status_code}")
        if response.status_code == 200:
            logger.debug(f"DrugBank search HTML content for {name}: {response.text[:1000]}...") # Log first 1000 chars
            soup = BeautifulSoup(response.text, 'html.parser')
            # The previous logic was looking for an exact text match, which might be too strict.
            # Let's try to find a link that contains the drug name in its href or text, and is within a relevant section.
            # Inspect DrugBank search results page to find a more robust selector.
            # For now, let's try a broader search for 'a' tags that have 'href' containing '/drugs/'
            # and whose text might be related to the name.
            drug_link = None
            for link in soup.find_all('a', href=True):
                if '/drugs/' in link['href'] and name.lower() in link.get_text().lower():
                    drug_link = link
                    break
            
            logger.debug(f"DrugBank link found for {name}: {drug_link}")
            if drug_link:
                return f"https://go.drugbank.com{drug_link['href']}"
            else:
                logger.debug(f"No suitable DrugBank link found for {name} after parsing.")
        else:
            logger.debug(f"DrugBank search failed for {name}: {response.status_code} - {response.text}")
    except (requests.exceptions.RequestException, AttributeError) as e:
        logger.error(f"Exception in get_drugbank_url_from_name for {name}: {e}")
    return None

# --- Core Data Generation Function ---

def get_compound_data(identifier: str) -> dict:
    logger.debug(f"Starting get_compound_data for identifier: {identifier}")
    if not identifier:
        logger.debug("Identifier is empty.")
        return {"error": "Identifier cannot be empty."}

    smiles = None
    iupac_name = None
    common_name = None
    sources = []
    pubchem_cid = None
    structure_2d_svg = None
    inchi = None
    inchi_key = None

    def add_source(db_name, url):
        if not any(s['db_name'] == db_name for s in sources):
            sources.append({'db_name': db_name, 'url': url})

    # 1. Try to parse identifier as SMILES
    try:
        mol_from_smiles = Chem.MolFromSmiles(identifier)
        if mol_from_smiles:
            smiles = identifier
            add_source('User-provided', '#')
            logger.debug(f"Identifier recognized as SMILES: {smiles}")
    except Exception as e:
        logger.debug(f"Failed to parse identifier as SMILES: {e}")

    # 2. Attempt PubChem search (by name or InChIKey if SMILES was found)
    current_pubchem_cid = None
    if smiles: # If SMILES was provided, try to get CID from its InChIKey
        try:
            mol = Chem.MolFromSmiles(smiles)
            if mol:
                inchi = Chem.MolToInchi(mol)
                inchi_key = Chem.InchiToInchiKey(inchi)
                logger.debug(f"Derived InChIKey from SMILES: {inchi_key}")
                current_pubchem_cid = get_cid_from_inchikey(inchi_key)
        except Exception as e:
            logger.error(f"Error getting InChIKey/CID from SMILES: {e}")
    
    if not current_pubchem_cid: # If no CID yet, try by identifier name
        current_pubchem_cid = get_cid_from_pubchem(identifier)

    if current_pubchem_cid:
        logger.debug(f"PubChem CID {current_pubchem_cid} found for {identifier}.")
        pubchem_cid = current_pubchem_cid # Set the main pubchem_cid
        
        # Always try to get SMILES from PubChem if CID is available
        pubchem_smiles = get_smiles_from_pubchem(pubchem_cid)
        if pubchem_smiles:
            if not smiles: # Only set smiles if not already found
                smiles = pubchem_smiles
            add_source('PubChem', f"https://pubchem.ncbi.nlm.nih.gov/compound/{pubchem_cid}")
            
            # Get names from PubChem
            names = get_names_from_pubchem(pubchem_cid)
            if names['iupac_name']:
                iupac_name = names['iupac_name']
            if names['common_name']:
                common_name = names['common_name']
        else:
            logger.debug(f"No SMILES found from PubChem for CID {pubchem_cid}.")

    # 3. Attempt ChEMBL search
    chembl_smiles = get_smiles_from_chembl(identifier)
    if chembl_smiles:
        if not smiles: # Only set smiles if not already found
            smiles = chembl_smiles
        add_source('ChEMBL', f"https://www.ebi.ac.uk/chembl/g/#search_results/all/query={urllib.parse.quote(identifier)}")

    # 4. After all SMILES attempts, if SMILES is available, generate SVG and derive InChI/InChIKey
    if smiles:
        structure_2d_svg = generate_2d_structure_svg(smiles)
        try:
            mol = Chem.MolFromSmiles(smiles)
            if mol:
                inchi = Chem.MolToInchi(mol)
                inchi_key = Chem.InchiToInchiKey(inchi)
                logger.debug(f"Derived InChIKey: {inchi_key}")
        except Exception as e:
            logger.error(f"Error deriving InChI/InChIKey from SMILES {smiles}: {e}")

    # 5. Attempt DrugBank URL
    drugbank_url = get_drugbank_url_from_name(identifier)
    if drugbank_url:
        add_source('DrugBank', drugbank_url)
        logger.debug(f"DrugBank URL {drugbank_url} found for {identifier}.")

    molecular_formula = None
    molecular_weight = None

    if smiles:
        try:
            mol = Chem.MolFromSmiles(smiles)
            if mol:
                molecular_formula = rdMolDescriptors.CalcMolFormula(mol)
                molecular_weight = rdMolDescriptors.CalcExactMolWt(mol)
                logger.debug(f"Calculated Molecular Formula: {molecular_formula}, Molecular Weight: {molecular_weight}")
        except Exception as e:
            logger.error(f"Error calculating molecular formula or weight for SMILES {smiles}: {e}")

    smiles_normalized = None
    if smiles:
        try:
            smiles_normalized = standardize_smiles(smiles)
        except Exception as e:
            logger.error(f"Error standardizing SMILES {smiles}: {e}")

    return {
        "smiles_raw": smiles,
        "smiles_normalized": smiles_normalized,
        "iupac_name": iupac_name,
        "common_name": common_name,
        "sources": sources,
        "pubchem_cid": pubchem_cid,
        "structure_2d_svg": structure_2d_svg,
        "inchi": inchi,
        "inchi_key": inchi_key,
        "molecular_formula": molecular_formula,
        "molecular_weight": molecular_weight
    }

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Fetch and process chemical data.")
    parser.add_argument("identifier", type=str, help="The chemical identifier (name, SMILES, etc.).")
    args = parser.parse_args()

    result = get_compound_data(args.identifier)
    print(json.dumps(result, indent=4))
