# MacrocycleWizard/CreateFig/FigGenerator.py

import io
import os
from xml.sax.saxutils import escape

from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D
from tqdm import tqdm
from molvs import standardize_smiles

from ..base import MacrocycleCalculator

# Enable CoordGen as the preferred 2D coordinate generator
# (gives ChemDraw-like zig-zag macrocycles instead of regular polygons)
rdDepictor.SetPreferCoordGen(True)


def _find_font(candidates):
    for path in candidates:
        if os.path.exists(path):
            return path
    return None


# ChemDraw (ACS 1996) uses Arial for labels and Arial Bold for captions
_FONT_REGULAR = _find_font([
    "/System/Library/Fonts/Supplemental/Arial.ttf",              # macOS
    "C:/Windows/Fonts/arial.ttf",                                 # Windows
    "/usr/share/fonts/truetype/msttcorefonts/Arial.ttf",          # Linux
    "/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf",   # Docker / Streamlit Cloud
    "/usr/share/fonts/truetype/liberation2/LiberationSans-Regular.ttf",
])
_FONT_BOLD = _find_font([
    "/System/Library/Fonts/Supplemental/Arial Bold.ttf",
    "C:/Windows/Fonts/arialbd.ttf",
    "/usr/share/fonts/truetype/msttcorefonts/Arial_Bold.ttf",
    "/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf",
    "/usr/share/fonts/truetype/liberation2/LiberationSans-Bold.ttf",
])

# Soft peach halo, identical to the ChemDraw highlight colour used in the manuscript
DEFAULT_HIGHLIGHT = (1.0, 0.85, 0.80)


class MoleculeVisualizer(MacrocycleCalculator):
    """
    MoleculeVisualizer: Generate visual representations of macrocyclic molecules

    This class provides methods to create PNG and SVG images with optional
    macrocycle ring highlighting.

    Two styles are available:
      - "chemdraw" (default): black atom labels, Arial, thicker bonds, a soft
        continuous halo behind the macrocycle and a bold caption, mimicking
        the ACS 1996 ChemDraw document style.
      - "classic": the original RDKit look (coloured heteroatoms, red highlight).
    """

    def __init__(self, list_of_smiles):
        self.smiles = list_of_smiles

    # ------------------------------------------------------------------ helpers
    def _standardise(self, smiles):
        """Standardize a SMILES string"""
        try:
            return standardize_smiles(smiles)
        except Exception:
            return smiles

    def _create_directory(self, path):
        """Create a directory if it doesn't exist"""
        try:
            os.makedirs(path, exist_ok=True)
            return True
        except OSError as e:
            print(f"Error creating directory {path}: {e}")
            return False

    def _get_macrocycle_atoms(self, mol):
        """Return the atom indices of the largest ring (the macrocycle)."""
        if mol is None:
            return []
        try:
            rings = mol.GetRingInfo().AtomRings()
            return list(max(rings, key=len)) if rings else []
        except Exception:
            return []

    def _get_macrocycle_bonds(self, mol, ring_atoms):
        """Return the bond indices whose two atoms both lie in the macrocycle."""
        if not ring_atoms:
            return []
        ring_atoms_set = set(ring_atoms)
        return [b.GetIdx() for b in mol.GetBonds()
                if b.GetBeginAtomIdx() in ring_atoms_set
                and b.GetEndAtomIdx() in ring_atoms_set]

    # ----------------------------------------------------------- draw options
    @staticmethod
    def _apply_chemdraw_style(opts, line_width, color_atoms):
        if color_atoms:
            # Coloured heteroatom labels (O red, N blue, ...) but black bonds,
            # the way ChemDraw colours atoms
            if hasattr(opts, "singleColourBonds"):
                opts.singleColourBonds = True
        else:
            opts.useBWAtomPalette()              # all-black labels, as in ChemDraw
        if _FONT_REGULAR:
            opts.fontFile = _FONT_REGULAR
        opts.bondLineWidth = line_width
        opts.scaleBondWidth = False
        opts.multipleBondOffset = 0.18           # ChemDraw BondSpacing = 18 %
        opts.additionalAtomLabelPadding = 0.08
        opts.fillHighlights = True
        opts.continuousHighlight = True
        opts.atomHighlightsAreCircles = True
        opts.highlightRadius = 0.22              # round joints, no big blobs
        opts.highlightBondWidthMultiplier = 10   # wide, soft halo band
        opts.padding = 0.06

    def _prepare_mol(self, smiles):
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return None
        rdDepictor.Compute2DCoords(mol)
        rdDepictor.StraightenDepiction(mol)      # snap to 30 deg angles, like ChemDraw
        return mol

    def _render(self, mol, legend, fmt, highlight_ring, img_size, legend_font_size,
                style, highlight_color, bond_length, line_width, color_atoms):
        """Draw one molecule; returns bytes (PNG) or str (SVG)."""
        width, height = img_size
        chemdraw = style == "chemdraw"

        # In ChemDraw style the caption is drawn separately (bold), so the
        # molecule gets a panel that leaves room for it underneath. PNG needs a
        # bold TTF for that; without one, fall back to RDKit's own legend.
        bold_caption = chemdraw and bool(legend) and (fmt == "svg" or _FONT_BOLD is not None)
        legend_h = int(legend_font_size * 2.0) if bold_caption else 0
        panel_h = height - legend_h
        if fmt == "png":
            drawer = rdMolDraw2D.MolDraw2DCairo(width, height, width, panel_h)
        else:
            drawer = rdMolDraw2D.MolDraw2DSVG(width, height, width, panel_h)

        opts = drawer.drawOptions()
        opts.clearBackground = False             # transparent background
        opts.addStereoAnnotation = False
        opts.legendFontSize = legend_font_size
        if chemdraw:
            self._apply_chemdraw_style(opts, line_width, color_atoms)
        if bond_length:
            opts.fixedBondLength = bond_length   # same scale for every molecule

        kwargs = {}
        if highlight_ring:
            ring_atoms = self._get_macrocycle_atoms(mol)
            ring_bonds = self._get_macrocycle_bonds(mol, ring_atoms)
            if chemdraw:
                atom_col = bond_col = highlight_color or DEFAULT_HIGHLIGHT
            else:
                atom_col = highlight_color or (1.0, 0.8, 0.8)
                bond_col = highlight_color or (1.0, 0.3, 0.3)
            kwargs = dict(
                highlightAtoms=ring_atoms,
                highlightBonds=ring_bonds,
                highlightAtomColors={a: atom_col for a in ring_atoms},
                highlightBondColors={b: bond_col for b in ring_bonds},
            )

        drawer.DrawMolecule(mol, legend="" if bold_caption else str(legend), **kwargs)
        drawer.FinishDrawing()
        data = drawer.GetDrawingText()

        if not bold_caption:
            return data

        # Place the bold caption just under the lowest atom (+ label room)
        lowest = max(drawer.GetDrawCoords(i).y for i in range(mol.GetNumAtoms()))
        y_top = min(lowest + 0.9 * legend_font_size, height - 1.3 * legend_font_size)
        return self._add_caption(data, fmt, str(legend), width, y_top, legend_font_size)

    @staticmethod
    def _add_caption(data, fmt, text, width, y_top, size):
        if fmt == "svg":
            y = y_top + 0.8 * size  # SVG y is the baseline
            caption = (f"<text x='{width / 2:.1f}' y='{y:.1f}' text-anchor='middle' "
                       f"font-family='Arial, Helvetica, sans-serif' font-weight='bold' "
                       f"font-size='{size}px' fill='#000000'>{escape(text)}</text>\n")
            return data.replace("</svg>", caption + "</svg>")

        from PIL import Image, ImageDraw, ImageFont
        img = Image.open(io.BytesIO(data)).convert("RGBA")
        draw = ImageDraw.Draw(img)
        font = ImageFont.truetype(_FONT_BOLD, size)
        text_w = draw.textlength(text, font=font)
        draw.text(((width - text_w) / 2, y_top), text, font=font, fill=(0, 0, 0, 255))
        buf = io.BytesIO()
        img.save(buf, format="PNG")
        return buf.getvalue()

    # ------------------------------------------------------------ main driver
    def _generate(self, fmt, mol_ids, output_dir, highlight_ring, img_size,
                  legend_font_size, style, highlight_color, bond_length, line_width,
                  color_atoms):
        if output_dir is None:
            output_dir = os.path.join(os.getcwd(), "Overall_images")
        if not self._create_directory(output_dir):
            print("Failed to create output directory. Exiting.")
            return

        if mol_ids is None:
            mol_ids = [f"Molecule_{i}" for i in range(len(self.smiles))]
        if len(mol_ids) != len(self.smiles):
            print("Error: Length of mol_ids must match length of smiles_list.")
            return

        # Standardize SMILES and keep only unique molecules
        unique_mols = {}
        for i, smiles in enumerate(self.smiles):
            std_smiles = self._standardise(smiles)
            if std_smiles and std_smiles not in unique_mols:
                unique_mols[std_smiles] = mol_ids[i]

        print(f"Generating {fmt.upper()} images for {len(unique_mols)} unique molecules...")
        for smiles, mol_id in tqdm(unique_mols.items(), total=len(unique_mols)):
            try:
                mol = self._prepare_mol(smiles)
                if mol is None:
                    print(f"Failed to parse SMILES for {mol_id}: {smiles}")
                    continue
                data = self._render(mol, mol_id, fmt, highlight_ring, img_size,
                                    legend_font_size, style, highlight_color,
                                    bond_length, line_width, color_atoms)
                path = os.path.join(output_dir, f"{mol_id}.{fmt}")
                with open(path, "wb" if fmt == "png" else "w") as f:
                    f.write(data)
            except Exception as e:
                print(f"Error creating {fmt.upper()} for molecule {mol_id}: {e}")

        print(f"Processing completed. {fmt.upper()} images saved to: {output_dir}")

    # ------------------------------------------------------------- public API
    def generate_png(self, mol_ids=None, output_dir=None, highlight_ring=False,
                     img_size=(600, 600), legend_font_size=24, style="chemdraw",
                     highlight_color=None, bond_length=None, line_width=2.0,
                     color_atoms=False):
        """
        Generate PNG images (transparent background) for all molecules

        Parameters:
        -----------
        mol_ids : list, optional
            List of molecule IDs/names. If None, auto-generated as "Molecule_0", ...
        output_dir : str, optional
            Output directory path. If None, uses "./Overall_images"
        highlight_ring : bool, optional
            Whether to highlight the macrocycle ring (default: False)
        img_size : tuple, optional
            Image size as (width, height) in pixels (default: (600, 600))
        legend_font_size : int, optional
            Font size for molecule legend (default: 24)
        style : str, optional
            "chemdraw" (default) or "classic" (original RDKit look)
        highlight_color : tuple, optional
            RGB tuple (0-1) for the ring halo. Default: ChemDraw peach (1, 0.85, 0.80)
        bond_length : float, optional
            Fixed bond length in pixels so all molecules share the same scale
            (like a ChemDraw sheet). None = fit each molecule to the canvas.
        line_width : float, optional
            Bond line width in pixels for the "chemdraw" style (default: 2.0)
        color_atoms : bool, optional
            "chemdraw" style only: colour heteroatom labels (O red, N blue, ...)
            while keeping bonds black. Default False (all black, like ChemDraw).
        """
        self._generate("png", mol_ids, output_dir, highlight_ring, img_size,
                       legend_font_size, style, highlight_color, bond_length, line_width,
                       color_atoms)

    def generate_svg(self, mol_ids=None, output_dir=None, highlight_ring=False,
                     img_size=(600, 600), legend_font_size=24, style="chemdraw",
                     highlight_color=None, bond_length=None, line_width=2.0,
                     color_atoms=False):
        """
        Generate SVG images (transparent background) for all molecules.
        Parameters are identical to generate_png.
        """
        self._generate("svg", mol_ids, output_dir, highlight_ring, img_size,
                       legend_font_size, style, highlight_color, bond_length, line_width,
                       color_atoms)

    def generate_both(self, mol_ids=None, output_dir=None, highlight_ring=False,
                      img_size=(600, 600), legend_font_size=24, style="chemdraw",
                      highlight_color=None, bond_length=None, line_width=2.0,
                      color_atoms=False):
        """
        Generate both PNG and SVG images for all molecules.
        Parameters are identical to generate_png.
        """
        args = (mol_ids, output_dir, highlight_ring, img_size, legend_font_size,
                style, highlight_color, bond_length, line_width, color_atoms)
        print("=" * 60)
        print("Generating PNG images...")
        print("=" * 60)
        self.generate_png(*args)

        print("\n" + "=" * 60)
        print("Generating SVG images...")
        print("=" * 60)
        self.generate_svg(*args)

        print("\n" + "=" * 60)
        print("All images generated successfully!")
        print("=" * 60)
