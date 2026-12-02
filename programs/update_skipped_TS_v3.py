
import os
import re
import numpy as np
import networkx as nx
from numpy.linalg import svd, det, norm
from scipy.optimize import linear_sum_assignment
import pdb

# --- 共有結合半径の辞書（単位: Å） ---
covalent_radii = {
    'H': 0.31,
    'C': 0.76,
    'O': 0.66,
    'S': 1.03,
    # 必要に応じて他の元素も追加
}

def bond_threshold(atom1, atom2, factor=1.3):
    """ 2原子間の結合とみなす閾値 """
    return factor * (covalent_radii[atom1] + covalent_radii[atom2])

# --- TSファイルから構造ブロックを抽出する関数 ---
def extract_structure_from_ts_file(ts_filename):
    """
    ts_filename: 例 "HCOOH_ADDF_TS2.log"
    「MAXIMUM INTER-PARTICLE DISTANCE EXCEEDED, REACHED DC」という行を探し、
    その直前にある"# STEP"ブロックから原子座標行（例：5行分）を抽出する。
    ※ここではSTEP直後の5行を座標行としてパースする例です。
    """
    with open(ts_filename, "r") as f:
        lines = f.readlines()
    
    marker = "MAXIMUM INTER-PARTICLE DISTANCE EXCEEDED, REACHED DC"
    marker_index = None
    for i, line in enumerate(lines):
        if marker in line:
            marker_index = i
            break
    if marker_index is None:
        raise ValueError("マーカー行が見つかりませんでした。")
    
    # STEP行を逆順で探す
    step_header_index = None
    for j in range(marker_index - 1, -1, -1):
        if lines[j].startswith("# STEP"):
            step_header_index = j
            break
    if step_header_index is None:
        raise ValueError("STEPヘッダーが見つかりませんでした。")
    
    # STEPヘッダー直後の5行を抽出（原子座標と原子種が記載されている前提）
    coordinate_lines = lines[step_header_index + 1: step_header_index + 1 + 5]
    
    atoms = []
    coords = []
    for cline in coordinate_lines:
        parts = cline.split()
        if len(parts) < 4:
            continue
        atom = parts[0]
        x, y, z = map(float, parts[1:4])
        atoms.append(atom)
        coords.append([x, y, z])
    return atoms, np.array(coords)

# --- 連結成分（フラグメント）に分離する関数 ---
def get_fragments(atoms, coords):
    """
    原子とその座標から、結合距離に基づきグラフを構築し、連結成分（フラグメント）を返す
    """
    n = len(atoms)
    G = nx.Graph()
    G.add_nodes_from(range(n))
    for i in range(n):
        for j in range(i+1, n):
            dist = np.linalg.norm(coords[i] - coords[j])
            thresh = bond_threshold(atoms[i], atoms[j])
            if dist < thresh:
                G.add_edge(i, j)
    components = list(nx.connected_components(G))
    fragments = []
    for comp in components:
        comp_atoms = [atoms[i] for i in comp]
        comp_coords = np.array([coords[i] for i in comp])
        fragments.append((comp_atoms, comp_coords))
    return fragments

# --- 候補EQファイルから候補構造をパースする関数 ---
def parse_eq_candidates(eq_filename):
    """
    eq_filename: 例 "H2O_ADDF_EQ_list.log"
    各候補は "# Geometry of EQ X, ..." から始まるブロックとし、
    最初の数行（原子座標部分）を抽出する。
    ここでは各候補の原子座標と候補番号（X）を返すリストを作成。
    """
    candidates = []
    with open(eq_filename, "r") as f:
        lines = f.readlines()
    
    block = []
    current_eq = None
    for line in lines:
        if line.startswith("# Geometry of EQ"):
            # 前ブロックのパース
            if block and current_eq is not None:
                atoms = []
                coords = []
                # ここでは候補構造は例として3原子の座標があるとする
                for bline in block[:3]:
                    parts = bline.split()
                    if len(parts) < 4: continue
                    atoms.append(parts[0])
                    coords.append(list(map(float, parts[1:4])))
                candidates.append({
                    "eq_number": current_eq,
                    "atoms": atoms,
                    "coords": np.array(coords)
                })
            m = re.search(r"EQ\s*(\d+)", line)
            current_eq = m.group(1) if m else None
            block = []
        else:
            if line.strip():
                block.append(line)
    if block and current_eq is not None:
        atoms = []
        coords = []
        for bline in block[:3]:
            parts = bline.split()
            if len(parts) < 4: continue
            atoms.append(parts[0])
            coords.append(list(map(float, parts[1:4])))
        candidates.append({
            "eq_number": current_eq,
            "atoms": atoms,
            "coords": np.array(coords)
        })
    return candidates

def extract_structure_from_min_file(min_filename):
    """
    min_filename: 例 "CO_MIN.log" または "H2_MIN.log"
    ファイルの末尾近くにある "Optimized structure," という行を後ろから検索し、
    その直後の座標部分（ここでは2原子分子なので2行）を抽出する。
    """
    with open(min_filename, "r") as f:
        lines = f.readlines()
    
    start_index = None
    # ファイルの最後から逆順に "Optimized structure," を検索する
    for i in range(len(lines)-1, -1, -1):
        if lines[i].startswith("Optimized structure,"):
            start_index = i
            break
    if start_index is None:
        raise ValueError(f"{min_filename} に 'Optimized structure,' セクションが見つかりませんでした。")
    
    # 2原子分子の場合、直後の2行を座標行として抽出
    coordinate_lines = lines[start_index+1 : start_index+1+2]
    atoms = []
    coords = []
    for cline in coordinate_lines:
        parts = cline.split()
        if len(parts) < 4:
            continue
        atom = parts[0]
        x, y, z = map(float, parts[1:4])
        atoms.append(atom)
        coords.append([x, y, z])
    return atoms, np.array(coords)

def parse_min_candidate(min_filename):
    """
    MINファイルから1候補（最適化された構造）を取得し、候補構造の辞書を返す。
    ここでは、extract_structure_from_min_file() を利用して構造を抽出します。
    """
    atoms, coords = extract_structure_from_min_file(min_filename)
    return {"eq_number": "", "atoms": atoms, "coords": coords}


# --- フラグメントの組成から候補EQファイルのディレクトリ名を決定する関数 ---
def determine_fragment_type(fragment_atoms):
    """
    fragment_atoms: 例 ["C", "O", "O"] など
    フラグメントの原子組成に応じて、対応する構造のタイプを返します。
    """
    comp = {}
    for a in fragment_atoms:
        comp[a] = comp.get(a, 0) + 1

    # すべてのキーが一致しているかチェックする方法
    if comp == {'O': 1, 'H': 2}:
        return "H2O"
    elif comp == {'S': 1, 'H': 2}:
        return "H2S"
    elif comp == {'C': 1, 'O': 1, 'H': 1}:
        return "COH"
    elif comp == { 'O': 1, 'C': 1, 'S': 1}:
        return "OCS"
    elif comp == {'C': 1, 'O': 1}:
        return "CO"
    elif comp == {'C': 1, 'S': 1}:
        return "CS"
    elif comp == {'S': 1, 'H': 1}:
        return "SH"
    elif comp == {'H': 2}:
        return "H2"
    else:
        return "Unknown"


# --- AO法を用いたRMSD計算の実装 ---
# --- 補助関数: emat ---
def emat(M, i, j, k):
    """
    M: 2次元 NumPy 配列（例えば S20）
    i,j,k: 1-indexed の列番号
    → 指定された3つの列を抽出し、3×3行列として返す。
    """
    return M[:, [i-1, j-1, k-1]]

# --- 補助関数: パーミュテーション行列 ---
def generate_permutation_matrices(n=3):
    """
    n×nの全パーミュテーション行列を生成してリストで返す。
    """
    import itertools
    perms = list(itertools.permutations(range(n)))
    matrices = []
    for p in perms:
        M = np.zeros((n, n))
        for i, j in enumerate(p):
            M[i, j] = 1
        matrices.append(M)
    return matrices

def permatrix(i, n=3):
    """
    i: 1-indexed 番号 (1<= i <= n!; here n=3 so i=1..6)
    n: 行列サイズ
    → 生成したパーミュテーション行列リストのうち、i番目のものを返す。
    """
    perm_mats = generate_permutation_matrices(n)
    return perm_mats[i-1]


def s20mentai():
    """
    正二十面体の不変変換を生成する。
    MATLAB版では、S20 (3×12) の行列と各種 permatrix, emat の組み合わせによって
    120個の3×3行列 Motion20 が生成される。
    """
    GR = (1 + np.sqrt(5)) / 2  # 黄金比
    S20 = np.array([
        [GR, GR, 1, 0, 0, 1, -GR, -1, 0, 0, -1, -GR],
        [-1, 1, 0, -GR, -GR, 0, -1, 0, GR, GR, 0, 1],
        [0, 0, GR, 1, -1, -GR, 0, -GR, -1, 1, GR, 0]
    ])
    base = emat(S20, 1, 2, 3)
    inv_123 = np.linalg.inv(base)
    Motion20 = np.zeros((3, 3, 120))
    
    # 20組の列指定（MATLABの indices_list）
    indices_list = [
        (1,2,3),
        (1,3,4),
        (1,4,5),
        (1,5,6),
        (1,6,2),
        (5,6,8),
        (6,8,9),
        (6,9,2),
        (9,2,10),
        (10,2,3),
        (10,11,3),
        (11,4,3),
        (11,4,7),
        (4,5,7),
        (5,7,8),
        (12,7,8),
        (12,8,9),
        (12,9,10),
        (12,10,11),
        (12,11,7)
    ]
    # 6回ループし、各回において 20 個ずつ生成→全体で 120 個
    perm_mats = generate_permutation_matrices(3)  # 6個の3×3行列
    for i in range(1, 7):  # i=1,...,6
        for j, inds in enumerate(indices_list):  # j=0,...,19
            mat = emat(S20, *inds) @ perm_mats[i-1] @ inv_123
            index = 20*(i-1) + j  # Python 0-indexed
            Motion20[:, :, index] = mat
    return Motion20

def max_tr_h(M):
    """
    入力行列 M に対して、各行・各列から1個ずつ要素を選んで和を最大化する
    割当行列 T（0,1の値を持つ正方行列、つまりパーミュテーション行列）を返す。
    SciPy の Hungarian algorithm（linear_sum_assignment）は最小化問題用なので、
    -M を入力として用います。
    """
    row_ind, col_ind = linear_sum_assignment(-M)
    T = np.zeros_like(M)
    T[row_ind, col_ind] = 1
    return T

def opt_Rt(AA, BB, data_num, permit_mirror):
    """
    AA, BB: 3×n の座標行列 (NumPy arrays)
    data_num: n
    permit_mirror: ブール値、鏡像反転を許すか否か
    両者の重心を揃え、B*Aᵀ のSVDにより最適回転を求め、
    RMSD = norm(A_centered - R*B_centered) / sqrt(n) を返す。
    """
    A = AA.copy()
    B = BB.copy()
    Ag = np.sum(A, axis=1, keepdims=True) / data_num
    Bg = np.sum(B, axis=1, keepdims=True) / data_num
    A_centered = A - Ag
    B_centered = B - Bg
    U, _, Vt = svd(B_centered @ A_centered.T)
    if permit_mirror:
        R = Vt.T @ U.T
    else:
        hoge = np.eye(3)
        hoge[2, 2] = det(U) * det(Vt.T)
        R = Vt.T @ hoge @ U.T
    opt_val = norm(A_centered - R @ B_centered) / np.sqrt(data_num)
    return opt_val

def reorder_coords_by_label(label_ref, coords_mov, label_mov):
    """
    label_ref : list of length n, 基準となるラベル順序
    coords_mov: (n,3) または (3,n) の NumPy 配列、label_mov と対応
    label_mov : list of length n, coords_mov に対応するラベル
    
    → label_ref の並び順に合わせて coords_mov と label_mov の両方を並び替え、
      (coords_reordered, labels_reordered) のタプルで返す。
    """

    n = len(label_ref)
    if len(label_mov) != n:
        raise ValueError("label_ref と label_mov は同じ長さである必要があります")
    if sorted(label_ref) != sorted(label_mov):
        raise ValueError(f"ラベルの集合が一致しません: {sorted(label_ref)} vs {sorted(label_mov)}")
     
    # coords_mov を (n,3) に統一
    coords = coords_mov.copy()
    transpose_back = False
    if coords.shape == (3, n):
        coords = coords.T
        transpose_back = True 
    else: 
        raise ValueError("coords_mov は(3,n) の形状で与えてください")
    
    reordered_coords = np.zeros_like(coords)
    reordered_labels = [None]*n
    used = [False]*n
    
    # label_ref の順に並べ替え
    for i, lab in enumerate(label_ref):
        for j, lab2 in enumerate(label_mov):
            if not used[j] and lab2 == lab:
                reordered_coords[i] = coords[j]
                reordered_labels[i] = lab2
                used[j] = True
                break
    
    if transpose_back:
        reordered_coords = reordered_coords.T
    
    return reordered_coords, reordered_labels


def ICP(A, B, label_A, label_B, permit_mirror):
    """
    A, B: 3×n (または3×m) の座標行列（MATLAB版では A は3×data_num_A など）
    label_A, label_B: 各点のラベルリスト
    permit_mirror: 鏡像反転を許容するか否か
    ペナルティ行列も作り、ラベル不一致では -∞ を代入する。
    その上で、2つの場合（点数が等しい場合と異なる場合）でICPの反復処理を行います。
    """
    A = A.T
    B = B.T
    nA = A.shape[1]
    nB = B.shape[1]

    B, label_B = reorder_coords_by_label(label_A, B, label_B)

    
    # penalty: ラベルが異なる組み合わせには -∞ を与える
    penalty = np.zeros((nB, nA))
    for i in range(nB):
        for j in range(nA):
            if label_B[i] != label_A[j]:
                penalty[i, j] = -np.inf

    Motion20 = s20mentai()  # 3×3×120の候補回転行列群
    umeyama = np.eye(3)
    umeyama[2, 2] = -1

    if nA == nB:
        tempF = 0
        best_T = np.eye(nA)
        Ag = np.sum(A, axis=1, keepdims=True) / nA
        Bg = np.sum(B, axis=1, keepdims=True) / nA
        A_centered = A - Ag
        B_centered = B - Bg
        
        for i in range(Motion20.shape[2]):
            R0 = Motion20[:, :, i]
            if det(R0) < 0 and not permit_mirror:
                continue
            T_current = np.eye(nA)
            R = R0.copy()
            for iteration in range(1000):
                # MATLAB: T = max_tr_h(A'*R*B + penalty)
                # Note: A_centered.T is (nA×3), R is 3×3, B_centered is 3×nA.
                M = A_centered.T @ R @ B_centered + penalty  # nA×nA
                T_mat = max_tr_h(M)
                # Update rotation via SVD of B_centered*T*A_centered'
                U, S_vals, Vt = svd(B_centered @ T_mat @ A_centered.T)
                if permit_mirror or det(U)*det(Vt.T) > 0:
                    R_new = Vt.T @ U.T
                else:
                    R_new = Vt.T @ umeyama @ U.T
                if np.array_equal(T_mat, T_current):
                    break
                T_current = T_mat.copy()
                R = R_new.copy()
            # MATLAB: maxF = trace(S)
            maxF = np.trace(np.diag(S_vals))
            if maxF > tempF:
                best_T = T_current.copy()
            tempF = max(tempF, maxF)
        RMSD_value = opt_Rt(A_centered, B_centered @ best_T, nA, permit_mirror)
        print(RMSD_value)
        return RMSD_value
    else:
        print("Error")
        exit()

# --- フラグメントと候補構造とのRMSD最小一致を調べる関数 ---
def match_fragment_to_candidate(fragment_atoms, fragment_coords, candidate_list):
    """
    fragment_coords: (N,3) の numpy 配列
    candidate_list: 候補構造のリスト（辞書形式）
    ※原子の順序が同じであることを前提（必要に応じて並び替えなど追加）
    """
    best_eq = None
    best_rmsd = float('inf')
    for cand in candidate_list:
        cand_atoms = cand["atoms"]
        cand_coords = cand["coords"]
        cand_coords = cand_coords.T

        if set(cand_atoms) != set(fragment_atoms):
            continue

        coords_aligned, labels_aligned = reorder_coords_by_label(fragment_atoms, cand_coords, cand_atoms)

        coords_aligned = coords_aligned.T

        rmsd_val = ICP(fragment_coords, coords_aligned, fragment_atoms, labels_aligned, True)
        if rmsd_val < best_rmsd:
            best_rmsd = rmsd_val
            best_eq = cand["eq_number"]
    # もし最小のRMSDが0.5を超える場合、警告を出力
    if best_rmsd > 0.5:
        print(f"Warning: Best RMSD for fragment {fragment_atoms} is {best_rmsd:.3f} Å, which exceeds the threshold of 0.5 Å.")

    return best_eq, best_rmsd

def update_connection_line(old_line, new_info_list):
    """
    old_line: 既存の CONNECTION 行（例："CONNECTION : 0 - DC" や "CONNECTION : DC - 1"）
    new_info_list: 新しい候補情報のリスト（例：["CO_MIN (RMSD=0.002)", "H2O_EQ0 (RMSD=0.007)"]）
    
    既存の行を " - " で分割し、各部分が "DC" であれば、その部分を新しい候補情報（セミコロン区切り）で置換します。
    数字など "DC" 以外の部分はそのまま残します。
    
    例:
      "CONNECTION : 0 - DC"  → "CONNECTION : 0 - CO_MIN (RMSD=0.002); H2O_EQ0 (RMSD=0.007)"
      "CONNECTION : DC - 1"  → "CONNECTION : CO2_EQ1 (RMSD=0.015); H2_MIN (RMSD=0.001) - 1"
    """
    prefix, sep, content = old_line.partition(":")
    if not sep:
        return old_line  # 形式が不正な場合はそのまま返す
    
    # " - " で分割して各部分をトリムする
    parts = [p.strip() for p in content.split(" - ")]
    # 新しい候補情報をセミコロン区切りにまとめる
    new_str = "; ".join(new_info_list)
    
    # 各部分が "DC" なら置換、それ以外は保持
    updated_parts = [new_str if part == "DC" else part for part in parts]
    updated_line = f"{prefix}: " + " - ".join(updated_parts) + "\n"
    return updated_line

def process_ts_block(ts_block):
    """
    ts_block: skipped_TS.log 内のTSブロック（リスト形式）
    TS番号を抽出し、対応する ADDF_TS ファイルから構造を取得、
    フラグメント分離と候補EQまたはMINとのRMSD比較を行い、
    既存の CONNECTION 行の "DC" 部分だけを新しい情報に置き換える。
    """
    block_str = "".join(ts_block)
    m = re.search(r"# Geometry of TS\s*(\d+)", block_str)
    if not m:
        return ts_block
    ts_number = m.group(1)
    ts_filename = f"HCOSH_ADDF_TS{ts_number}.log"

    try:
        atoms, coords = extract_structure_from_ts_file(ts_filename)
    except Exception as e:
        print(f"{ts_filename} の構造抽出に失敗: {e}")
        return ts_block

    # フラグメント分離
    fragments = get_fragments(atoms, coords)

    # 各フラグメントについて候補情報を生成
    connection_updates = []
    for frag_atoms, frag_coords in fragments:
        frag_type = determine_fragment_type(frag_atoms)
        if frag_type == "Unknown":
            connection_updates.append(f"{frag_type}")
            continue

        if len(frag_atoms) == 2:
            candidate_source = os.path.join("..", frag_type, f"{frag_type}_MIN.log")
            if not os.path.exists(candidate_source):
                print(f"{candidate_source} が見つかりません。")
                connection_updates.append(f"{frag_type}_MIN: None")
                continue
            candidate = parse_min_candidate(candidate_source)
            best_eq, rmsd_val = match_fragment_to_candidate(frag_atoms, frag_coords, [candidate])
            connection_updates.append(f"{frag_type}_MIN (RMSD={rmsd_val:.3f})")
        else:
            candidate_source = os.path.join("..", frag_type, f"{frag_type}_ADDF_EQ_list.log")
            if not os.path.exists(candidate_source):
                print(f"{candidate_source} が見つかりません。")
                connection_updates.append(f"{frag_type}_EQ: None")
                continue
            candidates = parse_eq_candidates(candidate_source)
            best_eq, rmsd_val = match_fragment_to_candidate(frag_atoms, frag_coords, candidates)
            connection_updates.append(f"{frag_type}_EQ{best_eq} (RMSD={rmsd_val:.3f})")

    # ts_block内に既存の CONNECTION 行を探し、更新する
    updated_block = []
    connection_updated = False
    for line in ts_block:
        if line.startswith("CONNECTION"):
            # 既存の CONNECTION 行をパースして "DC" の部分だけ置換する
            new_line = update_connection_line(line, connection_updates.copy())
            updated_block.append(new_line)
            connection_updated = True
        else:
            updated_block.append(line)
    # もし元々 CONNECTION 行が存在しなかったら、末尾に追加する
    if not connection_updated:
        new_line = "CONNECTION : " + " - ".join(connection_updates) + "\n"
        updated_block.append(new_line)
    return updated_block



# --- メイン処理 ---
def main():
    with open("skipped_TS.log", "r") as f:
        skipped_lines = f.readlines()
    
    updated_lines = []
    ts_block = []
    inside_ts = False

    # ファイル全体を1行ずつ読み、"# Geometry of TS" で始まる行を見つけたらTSブロックの境界とする
    for line in skipped_lines:
        if line.startswith("# Geometry of TS"):
            if ts_block:
                updated_block = process_ts_block(ts_block)
                updated_lines.extend(updated_block)
                ts_block = []
            inside_ts = True
        if inside_ts:
            ts_block.append(line)
        else:
            updated_lines.append(line)
    if ts_block:
        updated_block = process_ts_block(ts_block)
        updated_lines.extend(updated_block)
    
    with open("skipped_TS_updated.log", "w") as f:
        f.writelines(updated_lines)
    print("skipped_TS_updated.log が生成されました。")
if __name__ == "__main__":

    main()

