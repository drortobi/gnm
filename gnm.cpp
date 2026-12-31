#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <string_view>
#include <vector>

#include "tnt/tnt.h"
#include "tnt/jama_eig.h"

using namespace std;
using namespace TNT;
using namespace JAMA;

constexpr float Rcut = 7.3f;
constexpr float Rcut2 = Rcut * Rcut;

struct Node {
    string name;
    float x = 0.0f;
    float y = 0.0f;
    float z = 0.0f;
};

struct HetAtm {
    string atom; // pre-trimmed atom name
    string mono; // monomer name
};

enum class StructFormat { PDB, MMCIF };

StructFormat detect_format(const string& path, size_t& ext_pos);
vector<Node> get_nodes(const string& path, StructFormat fmt, const vector<HetAtm>& hetero, bool use_hetero, bool all_models);
vector<Node> get_nodes_pdb(const string& pdb, const vector<HetAtm>& hetero, bool use_hetero, bool all_models);
vector<Node> get_nodes_cif(const string& cif, const vector<HetAtm>& hetero, bool use_hetero, bool all_models);
void report_models(const string& path, int models, bool all_models);
vector<vector<double>> calcCC(int amino_num, const Array2D<double>& V, const Array2D<double>& D, int slow_modes);
vector<HetAtm> read_hetero(const string& hetero_file_name);
bool is_selected_hetero(const vector<HetAtm>& hetero, string_view atom_field, string_view mono_field);

static inline float parse_coord(const char* line, size_t offset, size_t len) {
    char buf[16];
    std::memcpy(buf, line + offset, len);
    buf[len] = '\0';
    return std::strtof(buf, nullptr);
}

int main(int argc, char** argv) {
    ios::sync_with_stdio(false);

    if (argc <= 2) {
        cerr << "Usage: " << argv[0] << " <structure file> [-f (n) -s (n) -b -c (n) -k -n -m -a <hetatm>]\n"
             << " structure file: PDB (.pdb, .ent) or PDBx/mmCIF (.cif, .mmcif)\n"
             << " -s n output n slowest modes\n"
             << " -f n output n fastest modes\n"
             << " -b output calculated b-factors\n"
             << " -c n output cross correlation map (0 for all modes)\n"
             << " -n output nodes file\n"
             << " -k output kirchhoff matrix\n"
             << " -m use all models (default: first model only)\n"
             << " -a <hetero atoms>\n";
        return 1;
    }

    const string pdb_file_name = argv[1];

    // Extract base filename safely using size_t
    const size_t slash_pos = pdb_file_name.find_last_of("\\/");
    const size_t start_pos = (slash_pos == string::npos) ? 0 : slash_pos + 1;

    size_t ext_pos = string::npos;
    const StructFormat fmt = detect_format(pdb_file_name, ext_pos);
    if (ext_pos == string::npos || ext_pos < start_pos) {
        cerr << "unknown structure file type: " << pdb_file_name
             << " (expected .pdb, .ent, .cif or .mmcif)\n";
        return 1;
    }

    const string file_name = pdb_file_name.substr(start_pos, ext_pos - start_pos);

    int out_slow_modes = 6;
    int out_fast_modes = 6;
    int cc_modes = 0;
    bool out_fast = false, out_slow = false, out_bf = false;
    bool out_cc = false, out_nodes = false, out_kirchhoff = false, het = false;
    bool all_models = false;
    string hetero_file_name;

    for (int k = 2; k < argc; ++k) {
        if (argv[k][0] != '-' || std::strlen(argv[k]) != 2) {
            cerr << "unknown flag: " << argv[k] << '\n';
            return 1;
        }
        switch (argv[k][1]) {
            case 's':
                if (k + 1 < argc && std::isdigit(static_cast<unsigned char>(argv[k + 1][0]))) {
                    out_slow_modes = std::atoi(argv[++k]);
                    out_slow = true;
                } else {
                    cerr << "Missing number of slow modes to output\n";
                    return 1;
                }
                break;
            case 'f':
                if (k + 1 < argc && std::isdigit(static_cast<unsigned char>(argv[k + 1][0]))) {
                    out_fast_modes = std::atoi(argv[++k]);
                    out_fast = true;
                } else {
                    cerr << "Missing number of fast modes to output\n";
                    return 1;
                }
                break;
            case 'a':
                if (k + 1 < argc) {
                    hetero_file_name = argv[++k];
                    het = true;
                } else {
                    cerr << "Missing hetero atom file name\n";
                    return 1;
                }
                break;
            case 'b':
                out_bf = true;
                break;
            case 'k':
                out_kirchhoff = true;
                break;
            case 'c':
                out_cc = true;
                if (k + 1 < argc && std::isdigit(static_cast<unsigned char>(argv[k + 1][0]))) {
                    cc_modes = std::atoi(argv[++k]);
                }
                break;
            case 'n':
                out_nodes = true;
                break;
            case 'm':
                all_models = true;
                break;
            default:
                cerr << "unknown flag: " << argv[k] << '\n';
                return 1;
        }
    }

    const vector<HetAtm> hetero = het ? read_hetero(hetero_file_name) : vector<HetAtm>{};
    const vector<Node> nodes = get_nodes(pdb_file_name, fmt, hetero, het, all_models);
    const int amino_num = static_cast<int>(nodes.size());

    if (amino_num == 0) {
        cerr << "No valid nodes found in " << pdb_file_name << '\n';
        return 1;
    }

    // Build Kirchhoff matrix K in a single upper-triangular pass without sqrt()
    Array2D<double> K(amino_num, amino_num, 0.0);
    for (int i = 0; i < amino_num; ++i) {
        const float xi = nodes[i].x;
        const float yi = nodes[i].y;
        const float zi = nodes[i].z;
        double deg_i = K[i][i];

        for (int j = i + 1; j < amino_num; ++j) {
            const float dx = xi - nodes[j].x;
            const float dy = yi - nodes[j].y;
            const float dz = zi - nodes[j].z;
            const float r2 = dx * dx + dy * dy + dz * dz;

            if (r2 <= Rcut2) {
                K[i][j] = -1.0;
                K[j][i] = -1.0;
                deg_i += 1.0;
                K[j][j] += 1.0;
            }
        }
        K[i][i] = deg_i;
    }

    if (out_kirchhoff) {
        ofstream Ftmp("kirkhoff.txt");
        for (int i = 0; i < amino_num; ++i) {
            for (int j = i + 1; j < amino_num; ++j) {
                if (K[i][j] != 0.0) {
                    Ftmp << i + 1 << ' ' << j + 1 << ' ' << K[i][j] << '\n';
                }
            }
        }
        for (int i = 0; i < amino_num; ++i) {
            if (K[i][i] != 0.0) {
                Ftmp << i + 1 << ' ' << i + 1 << ' ' << K[i][i] << '\n';
            }
        }
    }

    // Eigendecomposition: K = V * D * V'
    Eigenvalue<double> Eig(K);
    Array2D<double> D(amino_num, amino_num);
    Array2D<double> V(amino_num, amino_num);
    Eig.getD(D);
    Eig.getV(V);

    {
        ofstream EigenOut(file_name + "_eigen.txt");
        for (int i = 0; i < amino_num; ++i) {
            EigenOut << i << ' ' << D[i][i] << '\n';
        }
    }

    if (out_slow) {
        ofstream ModeOut(file_name + "_slowmodes.txt");
        ModeOut << scientific << setprecision(3);
        const int max_slow = std::min(out_slow_modes, amino_num - 1);
        for (int j = 0; j < amino_num; ++j) {
            ModeOut << nodes[j].name << '\t';
            for (int i = 1; i <= max_slow; ++i) {
                ModeOut << setw(12) << V[j][i] << '\t';
            }
            ModeOut << '\n';
        }
    }

    if (out_fast) {
        ofstream ModeOut(file_name + "_fastmodes.txt");
        ModeOut << scientific << setprecision(3);
        const int min_fast = std::max(0, amino_num - out_fast_modes);
        for (int j = 0; j < amino_num; ++j) {
            ModeOut << nodes[j].name << '\t';
            for (int i = amino_num - 1; i >= min_fast; --i) {
                ModeOut << setw(12) << V[j][i] << '\t';
            }
            ModeOut << '\n';
        }
    }

    if (out_cc) {
        const auto mat = calcCC(amino_num, V, D, cc_modes);
        ofstream CCOut(file_name + "_mat.txt");
        for (int i = 0; i < amino_num; ++i) {
            for (int j = 0; j < amino_num; ++j) {
                CCOut << setw(14) << mat[i][j] << ' ';
            }
            CCOut << '\n';
        }
    }

    if (out_bf) {
        ofstream BFOut(file_name + "_bfactor.txt");
        vector<double> invD(amino_num, 0.0);
        for (int j = 1; j < amino_num; ++j) {
            invD[j] = 1.0 / D[j][j];
        }
        for (int i = 0; i < amino_num; ++i) {
            double bfact = 0.0;
            for (int j = 1; j < amino_num; ++j) {
                bfact += V[i][j] * V[i][j] * invD[j];
            }
            BFOut << i << ' ' << bfact << '\n';
        }
    }

    if (out_nodes) {
        ofstream NDout(file_name + "_nodes.txt");
        for (int i = 0; i < amino_num; ++i) {
            NDout << i << '\t' << nodes[i].name << '\n';
        }
    }

    return 0;
}

// Picks the file format from the extension (case-insensitive).
// Sets ext_pos to the position of the extension's '.', or npos if it is not recognized.
StructFormat detect_format(const string& path, size_t& ext_pos) {
    ext_pos = string::npos;
    const size_t dot = path.find_last_of('.');
    const size_t slash = path.find_last_of("\\/");
    if (dot == string::npos || (slash != string::npos && dot < slash)) return StructFormat::PDB;

    string ext = path.substr(dot + 1);
    for (char& c : ext) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));

    if (ext == "pdb" || ext == "ent") {
        ext_pos = dot;
        return StructFormat::PDB;
    }
    if (ext == "cif" || ext == "mmcif") {
        ext_pos = dot;
        return StructFormat::MMCIF;
    }
    return StructFormat::PDB;
}

vector<Node> get_nodes(const string& path, StructFormat fmt, const vector<HetAtm>& hetero, bool use_hetero, bool all_models) {
    return fmt == StructFormat::MMCIF ? get_nodes_cif(path, hetero, use_hetero, all_models)
                                      : get_nodes_pdb(path, hetero, use_hetero, all_models);
}

// Tells the user when a multi-model file (e.g. NMR) was cut down to its first model.
void report_models(const string& path, int models, bool all_models) {
    if (models <= 1) return;
    if (all_models) {
        cerr << "note: " << path << " has " << models << " models; all of them were used\n";
    } else {
        cerr << "note: " << path << " has " << models
             << " models; only the first was used (use -m to use all models)\n";
    }
}

vector<Node> get_nodes_pdb(const string& pdb, const vector<HetAtm>& hetero, bool use_hetero, bool all_models) {
    ifstream PDBfile(pdb);
    if (!PDBfile) {
        cerr << "Can not open file " << pdb << '\n';
        std::exit(1);
    }

    vector<Node> nodes;
    nodes.reserve(512);

    string line;
    string prev_amino;
    int models = 0;              // number of MODEL records seen
    bool skip_model = false;     // inside a model after the first, and -m not given

    while (std::getline(PDBfile, line)) {
        const string_view sv(line);

        // MODEL / ENDMDL lines are short, so check them before the length filter.
        if (sv.substr(0, 6) == "MODEL " || sv == "MODEL") {
            ++models;
            skip_model = !all_models && models > 1;
            continue;
        }
        if (sv.substr(0, 6) == "ENDMDL") {
            skip_model = false;
            continue;
        }
        if (skip_model || line.size() < 54) continue;

        const string_view record = sv.substr(0, 6);
        const bool is_atom = (record.substr(0, 4) == "ATOM");
        const bool is_hetatm = use_hetero && (record == "HETATM");

        if (!is_atom && !is_hetatm) continue;

        const string_view current_amino = sv.substr(17, 10);
        const string_view atom_name2 = sv.substr(13, 2);
        const string_view atom_name3 = sv.substr(13, 3);

        if (!use_hetero) {
            const bool is_ca = (atom_name2 == "CA");
            const bool is_na = (atom_name3 == "P  " || atom_name3 == "C4'" || atom_name3 == "C2 ");
            if ((is_ca || is_na) && (!is_ca || prev_amino != current_amino)) {
                nodes.push_back({
                    string(current_amino),
                    parse_coord(line.data(), 30, 8),
                    parse_coord(line.data(), 38, 8),
                    parse_coord(line.data(), 46, 8)
                });
                if (is_ca) prev_amino = current_amino;
            }
        } else {
            const bool valid_ca = is_atom && (atom_name2 == "CA") && (prev_amino != current_amino);
            // Full atom-name field (columns 13-16): two-letter elements such as
            // "FE  " start in column 13, so columns 14-16 alone would miss them.
            const bool valid_het = is_hetatm && is_selected_hetero(hetero, sv.substr(12, 4), sv.substr(17, 3));
            if (valid_ca || valid_het) {
                nodes.push_back({
                    string(current_amino),
                    parse_coord(line.data(), 30, 8),
                    parse_coord(line.data(), 38, 8),
                    parse_coord(line.data(), 46, 8)
                });
                prev_amino = current_amino;
            }
        }
    }

    report_models(pdb, models, all_models);
    return nodes;
}

// ---------------------------------------------------------------------------
// PDBx/mmCIF reader
// ---------------------------------------------------------------------------

// Splits one mmCIF line into tokens. Handles 'quoted' and "quoted" values
// (a quote ends a value only when followed by whitespace or end of line, so
// atom names such as "C4'" work) and stops at a '#' comment.
static void cif_tokenize(const string& line, vector<string>& out) {
    const size_t n = line.size();
    size_t i = 0;
    while (i < n) {
        while (i < n && std::isspace(static_cast<unsigned char>(line[i]))) ++i;
        if (i >= n || line[i] == '#') break;

        const char c = line[i];
        if (c == '\'' || c == '"') {
            size_t j = i + 1;
            while (j < n && !(line[j] == c && (j + 1 == n || std::isspace(static_cast<unsigned char>(line[j + 1]))))) ++j;
            out.emplace_back(line, i + 1, j - i - 1);
            i = j + 1;
        } else {
            size_t j = i;
            while (j < n && !std::isspace(static_cast<unsigned char>(line[j]))) ++j;
            out.emplace_back(line, i, j - i);
            i = j;
        }
    }
}

static inline bool starts_with(string_view s, string_view prefix) {
    return s.size() >= prefix.size() && s.substr(0, prefix.size()) == prefix;
}

// '?' (unknown) and '.' (not applicable) are mmCIF's empty values.
static inline bool cif_is_null(const string& v) {
    return v.empty() || v == "?" || v == ".";
}

// Builds the residue label in the same 10-character layout the PDB reader
// takes from columns 18-27: "RES C NNNNI" (residue, chain, number, insertion code).
static string cif_residue_name(const string& comp, const string& chain, const string& seq, const string& ins) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%3s %s%4s%s",
                  comp.c_str(),
                  cif_is_null(chain) ? " " : chain.c_str(),
                  cif_is_null(seq) ? "" : seq.c_str(),
                  cif_is_null(ins) ? " " : ins.c_str());
    return buf;
}

vector<Node> get_nodes_cif(const string& cif, const vector<HetAtm>& hetero, bool use_hetero, bool all_models) {
    ifstream CIFfile(cif);
    if (!CIFfile) {
        cerr << "Can not open file " << cif << '\n';
        std::exit(1);
    }

    enum class State { Scan, LoopHeader, AtomTags, AtomRows };
    State state = State::Scan;

    vector<string> tags;    // _atom_site.* column names, in file order
    vector<string> tokens;  // values waiting to be grouped into a row
    int c_group = -1, c_atom = -1, c_comp = -1, c_chain = -1, c_seq = -1, c_ins = -1;
    int c_x = -1, c_y = -1, c_z = -1;
    int c_model = -1;

    // Model handling: rows of one model are contiguous in the file.
    int models = 0;          // number of distinct models seen
    string first_model;      // model number of the first row
    string last_model;       // model number of the previous row

    // Prefers the author (auth_*) column, which matches PDB-format numbering,
    // and falls back to the label_* column.
    auto find_col = [&](const char* auth, const char* label) {
        int found = -1;
        for (int i = 0; i < static_cast<int>(tags.size()); ++i) {
            if (tags[i] == auth) return i;
            if (label && tags[i] == label) found = i;
        }
        return found;
    };

    vector<Node> nodes;
    nodes.reserve(512);
    string prev_amino;

    auto process_row = [&](const string* row) {
        if (c_model >= 0) {
            const string& model = row[c_model];
            if (models == 0 || model != last_model) {
                ++models;
                last_model = model;
                if (models == 1) first_model = model;
            }
            if (!all_models && model != first_model) return;
        }

        const string& group = row[c_group];
        const bool is_atom = (group == "ATOM");
        const bool is_hetatm = use_hetero && (group == "HETATM");
        if (!is_atom && !is_hetatm) return;

        const string& atom = row[c_atom];
        const string& comp = row[c_comp];
        const string current_amino = cif_residue_name(
            comp,
            c_chain >= 0 ? row[c_chain] : string(),
            c_seq >= 0 ? row[c_seq] : string(),
            c_ins >= 0 ? row[c_ins] : string());

        bool take = false;
        bool remember = false;
        if (!use_hetero) {
            const bool is_ca = (atom == "CA");
            const bool is_na = (atom == "P" || atom == "C4'" || atom == "C2");
            take = (is_ca || is_na) && (!is_ca || prev_amino != current_amino);
            remember = take && is_ca;
        } else {
            const bool valid_ca = is_atom && (atom == "CA") && (prev_amino != current_amino);
            const bool valid_het = is_hetatm && is_selected_hetero(hetero, atom, comp);
            take = valid_ca || valid_het;
            remember = take;
        }

        if (take) {
            nodes.push_back({
                current_amino,
                std::strtof(row[c_x].c_str(), nullptr),
                std::strtof(row[c_y].c_str(), nullptr),
                std::strtof(row[c_z].c_str(), nullptr)
            });
            if (remember) prev_amino = current_amino;
        }
    };

    string line;
    while (std::getline(CIFfile, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();

        const size_t first = line.find_first_not_of(" \t");
        const string_view trimmed = (first == string::npos) ? string_view() : string_view(line).substr(first);

        if (state == State::Scan) {
            if (starts_with(trimmed, "loop_")) state = State::LoopHeader;
            continue;
        }

        if (state == State::LoopHeader || state == State::AtomTags) {
            if (starts_with(trimmed, "_atom_site.")) {
                string_view tag = trimmed.substr(11);
                tag = tag.substr(0, tag.find_first_of(" \t"));
                tags.emplace_back(tag);
                state = State::AtomTags;
                continue;
            }
            if (state == State::LoopHeader) {
                // A different category's loop: keep scanning.
                state = starts_with(trimmed, "loop_") ? State::LoopHeader : State::Scan;
                continue;
            }

            // First data line: resolve the columns we need.
            c_group = find_col("group_PDB", nullptr);
            c_atom  = find_col("auth_atom_id", "label_atom_id");
            c_comp  = find_col("auth_comp_id", "label_comp_id");
            c_chain = find_col("auth_asym_id", "label_asym_id");
            c_seq   = find_col("auth_seq_id", "label_seq_id");
            c_ins   = find_col("pdbx_PDB_ins_code", nullptr);
            c_x     = find_col("Cartn_x", nullptr);
            c_y     = find_col("Cartn_y", nullptr);
            c_z     = find_col("Cartn_z", nullptr);
            c_model = find_col("pdbx_PDB_model_num", nullptr);
            if (c_group < 0 || c_atom < 0 || c_comp < 0 || c_x < 0 || c_y < 0 || c_z < 0) {
                cerr << "mmCIF file " << cif << " is missing required _atom_site columns\n";
                std::exit(1);
            }
            state = State::AtomRows;
        }

        // State::AtomRows
        if (trimmed.empty() || trimmed[0] == '#') continue;
        if (starts_with(trimmed, "loop_") || trimmed[0] == '_' ||
            starts_with(trimmed, "data_") || starts_with(trimmed, "save_")) {
            break;  // end of the _atom_site loop
        }

        if (line[0] == ';') {
            // Multi-line text value: everything up to a line holding only ';'.
            string text = line.substr(1);
            while (std::getline(CIFfile, line)) {
                if (!line.empty() && line.back() == '\r') line.pop_back();
                if (!line.empty() && line[0] == ';') break;
                text += '\n';
                text += line;
            }
            tokens.push_back(std::move(text));
        } else {
            cif_tokenize(line, tokens);
        }

        // A row may span several lines; consume every complete row collected so far.
        const size_t ncols = tags.size();
        size_t used = 0;
        while (tokens.size() - used >= ncols) {
            process_row(tokens.data() + used);
            used += ncols;
        }
        tokens.erase(tokens.begin(), tokens.begin() + static_cast<ptrdiff_t>(used));
    }

    if (tags.empty()) {
        cerr << "No _atom_site loop found in mmCIF file " << cif << '\n';
        std::exit(1);
    }

    report_models(cif, models, all_models);
    return nodes;
}

vector<vector<double>> calcCC(int amino_num, const Array2D<double>& V, const Array2D<double>& D, int slow_modes) {
    const int num_modes = (slow_modes > 0 && slow_modes < amino_num) ? slow_modes : amino_num;

    vector<double> invD(num_modes, 0.0);
    for (int k = 1; k < num_modes; ++k) {
        invD[k] = 1.0 / D[k][k];
    }

    vector<vector<double>> mat(amino_num, vector<double>(amino_num, 0.0));

    // Cache-friendly i -> k -> j loop over the upper triangle
    for (int i = 0; i < amino_num; ++i) {
        double* row_i = mat[i].data();
        for (int k = 1; k < num_modes; ++k) {
            const double vik_invD = V[i][k] * invD[k];
            for (int j = i; j < amino_num; ++j) {
                row_i[j] += vik_invD * V[j][k];
            }
        }
    }

    // Precompute diagonal normalization factors before modifying mat[i][i]
    vector<double> inv_norm(amino_num, 0.0);
    for (int i = 0; i < amino_num; ++i) {
        if (mat[i][i] > 0.0) {
            inv_norm[i] = 1.0 / std::sqrt(mat[i][i]);
        }
    }

    // Normalize and mirror upper triangle to lower triangle
    for (int i = 0; i < amino_num; ++i) {
        mat[i][i] = 1.0;
        for (int j = i + 1; j < amino_num; ++j) {
            const double val = mat[i][j] * inv_norm[i] * inv_norm[j];
            mat[i][j] = val;
            mat[j][i] = val;
        }
    }

    return mat;
}

vector<HetAtm> read_hetero(const string& hetero_file_name) {
    ifstream Fhet(hetero_file_name);
    if (!Fhet) {
        cerr << "can not open hetero atom file name " << hetero_file_name << '\n';
        std::exit(1);
    }

    vector<HetAtm> hetero;
    HetAtm tmp;
    while (Fhet >> tmp.atom >> tmp.mono) {
        hetero.push_back(tmp);
    }
    return hetero;
}

bool is_selected_hetero(const vector<HetAtm>& hetero, string_view atom_field, string_view mono_field) {
    const size_t first = atom_field.find_first_not_of(' ');
    if (first == string_view::npos) return false;
    const size_t last = atom_field.find_last_not_of(' ');
    const string_view trimmed_atom = atom_field.substr(first, last - first + 1);

    for (const auto& h : hetero) {
        if (h.atom == trimmed_atom && h.mono == mono_field) {
            return true;
        }
    }
    return false;
}