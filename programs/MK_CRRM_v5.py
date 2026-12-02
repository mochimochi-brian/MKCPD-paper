#!/home5/Brian/anaconda3/envs/homcloud/bin/python
import re
import sys
import itertools

def extract_all_blocks(compound_file, mode="EQ"):
    """
    指定されたファイルから、全ての構造ブロックを抽出してリストで返す関数。
    modeが"EQ"の場合は、"# Geometry of EQ"で始まる各ブロックを抽出。
    modeが"MIN"の場合は、以前の実装と同様に、ファイル末尾付近の「Optimized structure, ...」
    から、"Stationary point was found"の直前までのブロックを１つだけ抽出し、その1ブロックのリストを返す。
    """
    try:
        with open(compound_file, 'r') as f:
            data = f.read()
    except FileNotFoundError:
        print(f"Warning: ファイル {compound_file} が見つかりません。", file=sys.stderr)
        return []
    if mode == "EQ":
        pattern = r"(# Geometry of EQ.*?)(?=\n# Geometry|\Z)"
        blocks = re.findall(pattern, data, re.DOTALL)
        return blocks
    elif mode == "MIN":
        lines = data.splitlines()
        start_idx = -1
        # ファイル末尾付近から逆順に "Optimized structure" 行を探す
        for i in range(len(lines)-1, -1, -1):
            if lines[i].strip().startswith("Optimized structure"):
                start_idx = i
                break
        if start_idx == -1:
            print(f"Warning: {compound_file} 内に 'Optimized structure' が見つかりません。", file=sys.stderr)
            return []
        end_idx = None
        for j in range(start_idx, len(lines)):
            if "Stationary point was found" in lines[j]:
                end_idx = j
                break
        if end_idx is None:
            end_idx = len(lines)
        block = "\n".join(lines[start_idx:end_idx]).strip()
        return [block]
    else:
        print(f"Warning: 不明なmode {mode} が指定されました。", file=sys.stderr)
        return []



def parse_geometry_block(block):
    """
    与えられたブロックから、原子座標とEnergyのみを抽出する。
    Energy行は複数ある場合、すべての値の単純和を計算する。
    座標行は、ヘッダー（"# Geometry ..." や "Optimized structure"など）以外で
    先頭がアルファベットから始まる行を対象とする。
    """
    lines = block.splitlines()
    result = {"coords": [], "energy": 0.0}
    for line in lines:
        line = line.strip()
        if not line:
            continue
        # Energy行の抽出（大文字小文字を区別せず）
        if line.lower().startswith("energy"):
            m_energy = re.search(r"energy\s*=\s*([-+]?[0-9]*\.?[0-9]+)", line, re.IGNORECASE)
            if m_energy:
                try:
                    result["energy"] += float(m_energy.group(1))
                except ValueError:
                    pass
        # ヘッダーや"Stationary"などは除外
        elif re.match(r"^(?!#)(?!Optimized)(?!Stationary)[A-Za-z]", line):
            result["coords"].append(line)
    return result


def create_CRRM_EQ_list(original_eq_file, skipped_ts_file, output_eq_file):
    # (1) 元のEQ_listの内容を読み込む
    with open(original_eq_file, 'r') as f:
        original_eq_data = f.read()

    # (2) 既存のEQ番号を抽出して最大値を取得
    eq_nums = re.findall(r"# Geometry of EQ\s+(\d+)", original_eq_data)
    eq_nums = [int(num) for num in eq_nums]
    max_eq = max(eq_nums) if eq_nums else 0

    new_eq_counter = max_eq + 1
    # processed_compounds: 複数参照の組み合わせ（compound_keysのソート済みタプル）→ 新規EQ番号のリスト
    processed_compounds = {}

    with open(skipped_ts_file, 'r') as f:
        skipped_data = f.read()
    # skipped_TS.log を "# Geometry of TS" を区切りとして分割する
    blocks = re.split(r'(?=# Geometry of TS)', skipped_data)

    new_blocks = []
    # mapping: 左側の頂点番号（文字列） → 新規EQ番号のリスト（後でTS_listの置換に使用）
    mapping = {}

    for block in blocks:
        if not block.strip():
            continue
        m_conn = re.search(r"CONNECTION\s*:\s*(.+)", block)
        if m_conn:
            connection_line = m_conn.group(1).strip()
            tokens = re.split(r"\s*[-–—]\s*", connection_line)
            if len(tokens) < 2:
                print("Warning: CONNECTION行が2つのトークンに分割できませんでした:", connection_line, file=sys.stderr)
                continue
            raw_blocks_list_list = []
            # 左右どちらに数字があるかで判定する
            token1 = tokens[0].strip()
            token2 = tokens[1].strip()
            vertex = None
            compound_info = None
            if token1.isdigit():
                vertex = token1
                compound_info = token2
            elif token2.isdigit():
                vertex = token2
                compound_info = token1
            else:
                print("Warning: CONNECTION行で数字が見つかりませんでした:", connection_line, file=sys.stderr)
                continue

            # compound_info の中の参照はセミコロンで区切られている
            compound_refs = [ref.strip() for ref in compound_info.split(';')]
            # 各参照のキーは (化合物名, タグ) の組みにする（EQの場合は番号部分を無視する）
            compound_keys_list = []
            # compound_blocks_list は、各参照から抽出されたブロック群（リスト）のリスト
            compound_blocks_list = []
            for ref in compound_refs:
                # RMSD情報の除去
                ref = re.sub(r'\s*\(RMSD=[^)]+\)', '', ref)
                # 例: "H2O_EQ0" または "CO_MIN" のパターン
                m_ref = re.match(r"([A-Za-z0-9]+)_(EQ(\d+)|MIN)$", ref)
                if not m_ref:
                    print(f"Warning: CONNECTION行に化合物パターンが見つかりません: {ref}", file=sys.stderr)
                    continue
                compound_name = m_ref.group(1).strip().upper()
                tag_full = m_ref.group(2)  # 例: "EQ0" または "MIN"
                # ここで EQ の場合は番号を無視して "EQ" に正規化
                if tag_full.startswith("EQ"):
                    normalized_tag = "EQ"
                else:
                    normalized_tag = tag_full
                compound_keys_list.append((compound_name, normalized_tag))
                if tag_full.startswith("EQ"):
                    filename = f"{compound_name}/{compound_name}_ADDF_EQ_list.log"
                    mode = "EQ"
                else:  # MINの場合
                    filename = f"{compound_name}/{compound_name}_MIN.log"
                    mode = "MIN"
                # 各参照について、ファイルからすべてのブロックを抽出
                all_blocks = extract_all_blocks(filename, mode=mode)
                if all_blocks:
                    paired = []
                    for b in all_blocks:
                        parsed = parse_geometry_block(b)
                        header_line = b.splitlines()[0].strip()
                        paired.append((parsed, header_line))
                    compound_blocks_list.append(paired)
                else:
                    print(f"Warning: {filename} に対応するブロックが見つかりませんでした。", file=sys.stderr)

            # 複数参照の場合、キーはソート済みタプルとして一意にする
            sorted_keys = sorted(compound_keys_list)
            composite_key = tuple(sorted_keys)

            # すでに同じ複合キーが処理済みなら、そのEQ番号リストを mapping に追加する
            if composite_key in processed_compounds:
                new_eq_list = processed_compounds[composite_key]
                if vertex not in mapping:
                    mapping[vertex] = []
                mapping[vertex].extend(new_eq_list)
                continue
            else:
                new_eq_list = []
                # 直積を取る：各参照から抽出したブロック群の組み合わせを生成
                for combo in itertools.product(*compound_blocks_list):
                    merged_coords = []
                    total_energy = 0.0
#                    for parsed in combination:
#                        merged_coords.extend(parsed["coords"])
#                        total_energy += parsed["energy"]
                    # --- ここから追加部分 ---
                    # 各元ブロックのヘッダー行を取り出して参照文字列を作成
                    product_refs = []
                    for (parsed, header_line), (compound_name, _) in zip(combo, compound_keys_list):
                        if header_line.startswith("# Geometry of EQ"):
                            num = re.search(r"# Geometry of EQ\s+(\d+)", header_line).group(1)
                            product_refs.append(f"{compound_name}_EQ{num}")
                        else:
                            product_refs.append(f"{compound_name}_MIN")

                        merged_coords.extend(parsed["coords"])
                        total_energy += parsed["energy"]
                    product_line = "Element of the direct product   : " + " ; ".join(product_refs)
                    # --- ここまで追加部分 ---
                    new_block_lines = []
                    new_block_lines.append(f"# Geometry of EQ {new_eq_counter}")
                    # 直積の由来を注記
                    new_block_lines.append(product_line)
                    new_block_lines.extend(merged_coords)
                    new_block_lines.append(f"Energy    = {total_energy:.12f}")
                    new_block = "\n".join(new_block_lines)
                    new_blocks.append(new_block)
                    new_eq_list.append(new_eq_counter)
                    new_eq_counter += 1
                processed_compounds[composite_key] = new_eq_list
                if vertex not in mapping:
                    mapping[vertex] = []
                mapping[vertex].extend(new_eq_list)
        else:
            print("Warning: ブロックに CONNECTION行が見つかりません。", file=sys.stderr)

    # 出力ファイルへ、元のEQ_listの内容と新規ブロックを追記する
    with open(output_eq_file, 'w') as f:
        f.write(original_eq_data)
        f.write("\n")
        for nb in new_blocks:
            f.write(nb)
            f.write("\n\n")
    return mapping, processed_compounds


def extract_all_ts_blocks(compound_file):
    """
    指定されたファイルから、全てのTS構造ブロックを抽出してリストで返す関数。
    ここでは、"# Geometry of TS" で始まる各ブロックを対象とする。
    """
    try:
        with open(compound_file, 'r') as f:
            data = f.read()
    except FileNotFoundError:
        print(f"Warning: TSファイル {compound_file} が見つかりません。", file=sys.stderr)
        return []
    pattern = r"(# Geometry of TS.*?)(?=\n# Geometry|\Z)"
    blocks = re.findall(pattern, data, re.DOTALL)
    return blocks

# TS ファイル構成のための関数群

"""
def replace_dc_in_ts_list(original_ts_file, output_eq_file, output_ts_file):

    product_to_eq = parse_crrm_eq_list(output_eq_file)
    usage = {}  # vertexごとの使用回数を記録
    new_lines = []
    with open(original_ts_file, 'r') as f:
        for line in f:
            if line.startswith("CONNECTION"):
                m1 = re.search(r"(CONNECTION\s*:\s*)(\d+)(\s*[-–—]\s*)DC", line)
                if m1:
                    prefix, vertex, dash = m1.groups()
                    if vertex in mapping:
                        idx = usage.get(vertex, 0)
                        if idx < len(mapping[vertex]):
                            new_eq = str(mapping[vertex][idx])
                            usage[vertex] = idx + 1
                            line = prefix + vertex + dash + new_eq
                else:
                    m2 = re.search(r"(CONNECTION\s*:\s*)DC(\s*[-–—]\s*)(\d+)", line)
                    if m2:
                        prefix, dash, vertex = m2.groups()
                        if vertex in mapping:
                            idx = usage.get(vertex, 0)
                            if idx < len(mapping[vertex]):
                                new_eq = str(mapping[vertex][idx])
                                usage[vertex] = idx + 1
                                line = prefix + new_eq + dash + vertex
            new_lines.append(line)
    with open(output_ts_file, 'w') as f:
        f.write("".join(new_lines))
"""
#次にEdgeとVeretexの直積を追加、そのための補助関数群
#作成したCRRM_EQ_list.logにをそのまま利用する


def compute_starting_ts_counter(ts_file):
    """
    ts_fileから逆順に読み込み、最初に現れる "# Geometry of TS <number>" 行の <number> を取得し、
    その値に1を加えた値を返す。TS番号が見つからなければ1を返す。
    """
    try:
        with open(ts_file, 'r') as f:
            lines = f.readlines()
    except FileNotFoundError:
        return 1
    for line in reversed(lines):
        if line.startswith("# Geometry of TS"):
            m = re.search(r"# Geometry of TS\s+(\d+)", line)
            if m:
                return int(m.group(1)) + 1
    return 1

def parse_crrm_eq_list(eq_list_file):
    """
    CRRM_EQ_list.log を読み込み、
    「Element of the direct product : X_EQi ; Y_EQj」または「X_MIN ; Y_EQj」等をキーに
    EQ番号を値とする辞書を返す。
    """
    product_to_eq = {}
    with open(eq_list_file, 'r') as f:
        data = f.read()
    # 各ブロックに分割
    blocks = re.split(r'(?=# Geometry of EQ\s+\d+)', data)
    for block in blocks:
        m_eq  = re.search(r"# Geometry of EQ\s+(\d+)", block)
        m_prod= re.search(r"Element of the direct product\s*:\s*(.+)", block)
        if m_eq and m_prod:
            eq_num  = int(m_eq.group(1))
            prod_key= " ; ".join(p.strip() for p in m_prod.group(1).split(";"))
            product_to_eq[prod_key] = eq_num
    return product_to_eq

def parse_connection_line(ts_block: str, compound_name: str):
    """
    ts_block の
      CONNECTION : i - j
    から i, j を取り出し、
    ((compound_name, i), (compound_name, j)) を返す。
    見つからなければ None。
    """
    m = re.search(r"CONNECTION\s*:\s*(\d+)\s*[-–—]\s*(\d+)", ts_block)
    if not m:
        return None
    i, j = int(m.group(1)), int(m.group(2))
    return ((compound_name, i), (compound_name, j))



def build_ts_product_map(skipped_ts_file: str) -> dict[int, str]:
    """
    skipped_TS.log を読み、
    各 "# Geometry of TS <orig_ts_id>" ブロックの
      CONNECTION : <vertex> - <compound_refs>
    の <compound_refs> 部分から RMSD 表記や末尾の「- 数字」を除去し、
    { orig_ts_id: "X_EQi ; Y_MIN" } のマップを返す。
    """
    ts_map = {}
    with open(skipped_ts_file, 'r') as f:
        data = f.read()
    # TSブロックごとに分割
    blocks = re.split(r'(?=# Geometry of TS\s+\d+)', data)
    for block in blocks:
        m_id   = re.search(r"# Geometry of TS\s+(\d+)", block)
        m_conn = re.search(r"CONNECTION\s*:\s*(.+)", block)
        if not m_id or not m_conn:
            continue
        ts_id = int(m_id.group(1))
        raw   = m_conn.group(1).strip()

        # 1) 「頂点番号 - 」の前半を切り捨てて、後半だけを取得
        #    例: "2 - CO_MIN ... ; H2O_EQ0 ... - 6" → "CO_MIN ... ; H2O_EQ0 ... - 6"
        parts = re.split(r"^\d+\s*[-–—]\s*", raw, maxsplit=1)[-1]

        # 2) RMSD 部分 を削除
        no_rmsd = re.sub(r"\s*\(RMSD=[^)]+\)", "", parts)

        # 3) 末尾に残った「- 数字」を削除
        cleaned = re.sub(r"\s*-\s*\d+\s*$", "", no_rmsd)

        # 4) セミコロン区切りで分割・空白除去し、再結合
        refs = [p.strip() for p in cleaned.split(";")]
        product_key = " ; ".join(refs)

        ts_map[ts_id] = product_key

    return ts_map


def replace_dc_in_ts_list(
    original_ts_file: str,
    skipped_ts_file: str,
    eq_list_file: str,
    output_ts_file: str
):
    # 1) skipped_TS.log から元TS→product_key マップを作成
    ts_product_map = build_ts_product_map(skipped_ts_file)

    # 2) CRRM_EQ_list.log から product_key→newEQ マップを取得
    product_to_eq = parse_crrm_eq_list(eq_list_file)

    # 3) TS_id→newEQ マップを合成
    ts_to_neweq = {
        ts_id: product_to_eq[prod_key]
        for ts_id, prod_key in ts_product_map.items()
        if prod_key in product_to_eq
    }

    new_lines = []
    current_ts_id = None

    with open(original_ts_file, 'r') as fin:
        for line in fin:
            # TSヘッダーを検出
            m_ts = re.match(r"# Geometry of TS\s+(\d+)", line)
            if m_ts:
                current_ts_id = int(m_ts.group(1))

            # CONNECTION 行かつ置換対象の TS のとき
            if line.startswith("CONNECTION") and current_ts_id in ts_to_neweq:
                new_eq = ts_to_neweq[current_ts_id]

                # 1) 右辺 DC → new_eq に置換
                #    "CONNECTION : 3 - DC" → "CONNECTION : 3 - 25"
                line = re.sub(
                    r"^(CONNECTION\s*:\s*\d+\s*[-–—]\s*)DC\s*$",
                    lambda m: f"{m.group(1)}{new_eq}",
                    line
                )

                # 2) 左辺 DC → new_eq に置換
                #    "CONNECTION : DC - 5" → "CONNECTION : 25 - 5"
                line = re.sub(
                    r"^(CONNECTION\s*:\s*)DC(\s*[-–—]\s*\d+\s*$)",
                    lambda m: f"{m.group(1)}{new_eq}{m.group(2)}",
                    line
                )

            new_lines.append(line)

    with open(output_ts_file, 'w') as fout:
        fout.write("".join(new_lines))

#本体

def append_cartesian_tslist_entries(
    eq_list_file: str,
    output_ts_file: str,
    starting_ts_counter: int
):
    product_to_eq = parse_crrm_eq_list(eq_list_file)

    # ペア抽出は省略。refs リストは ((A_name,A_tag,A_idx),(B_name,B_tag,B_idx)) のタプル集合とする
    # … refs の構築 …
    raw_products = list(product_to_eq.keys())
    refs = []
    for prod in raw_products:
        left, right = [p.strip() for p in prod.split(";")]

        def parse_ref(s):
            # 末尾の _MIN か _EQ<番号> を取り出す
            name, tag = s.rsplit("_", 1)
            if tag == "MIN":
                return (name, "MIN", None)
            elif tag.startswith("EQ"):
                # "EQ2" → 2
                idx = int(tag[2:])
                return (name, "EQ", idx)
            else:
                raise ValueError(f"Unknown tag in '{s}'")

        refs.append((parse_ref(left), parse_ref(right)))

    seen_pairs = set()
    filtered_refs = []
    for (A_name, A_tag, A_idx), (B_name, B_tag, B_idx) in refs:
        name_pair = (A_name, B_name)
        if name_pair in seen_pairs:
            continue
        seen_pairs.add(name_pair)
        filtered_refs.append(((A_name, A_tag), (B_name, B_tag)))
    print(f"DEBUG0: filtered_refs = {filtered_refs}", file=sys.stderr)
    
    with open(output_ts_file, 'r') as f:
        existing_ts = f.read()

    new_blocks = []
    ts_counter = starting_ts_counter

    for (A_name,A_tag),(B_name,B_tag) in filtered_refs:
        # TS_list_A × EQ_list_B
        # --- TS_list_A の取得（MINなら空リスト） ---
        if A_tag == "EQ":
            ts_file_A = f"{A_name}/{A_name}_ADDF_TS_list.log"
            ts_blocks_A = extract_all_ts_blocks(ts_file_A)
        else:
            ts_blocks_A = []

        # --- EQ_list_B の取得 ---
        if B_tag == "EQ":
            eq_file_B = f"{B_name}/{B_name}_ADDF_EQ_list.log"
            eq_blocks_B = extract_all_blocks(eq_file_B, mode="EQ")
        else:
            eq_file_B = f"{B_name}/{B_name}_MIN.log"
            eq_blocks_B = extract_all_blocks(eq_file_B, mode="MIN")
        for ts_raw in ts_blocks_A:
            parsed_ts = parse_geometry_block(ts_raw)
            conn = parse_connection_line(ts_raw, A_name)
            if not conn: continue
            (_, i), (_, j) = conn

            for eq_raw in eq_blocks_B:
                # B 側ブロック番号または MIN
                if B_tag=="EQ":
                    k = int(re.search(r"# Geometry of EQ\s+(\d+)", eq_raw).group(1))
                    prod_key1 = f"{A_name}_EQ{i} ; {B_name}_EQ{k}"
                    prod_key2 = f"{A_name}_EQ{j} ; {B_name}_EQ{k}"
                else:
                    k = None
                    prod_key1 = f"{A_name}_EQ{i} ; {B_name}_MIN"
                    prod_key2 = f"{A_name}_EQ{j} ; {B_name}_MIN"

                # 両端の新 EQ 番号を取得
                eq1 = product_to_eq.get(prod_key1)
                eq2 = product_to_eq.get(prod_key2)
                if eq1 is None or eq2 is None:
                    print(f"Warning: missing mapping for {prod_key1} or {prod_key2}", file=sys.stderr)
                    continue

                total_energy = parsed_ts["energy"] + parse_geometry_block(eq_raw)["energy"]

                lines = [f"# Geometry of TS {ts_counter}"]
                coords = parsed_ts["coords"]
                if coords and coords[-1].startswith("CONNECTION"):
                    coords = coords[:-1]
                lines += coords
                lines.append(f"In original list connection : {A_name}_EQ{i} - {A_name}_EQ{j}")
                lines += parse_geometry_block(eq_raw)["coords"]
                if B_tag=="EQ":
                    lines.append(f"Additive vertex : {B_name}_EQ{k}")
                else:
                    lines.append(f"Additive vertex : {B_name}_MIN")
                # ここで両端とも新 EQ 番号を使う
                lines.append(f"CONNECTION : {eq1} - {eq2}")
                lines.append(f"Energy    = {total_energy:.12f}")

                new_blocks.append("\n".join(lines))
                ts_counter += 1

        # TS_list_B × EQ_list_A も同様に
        if B_tag == "EQ":
            ts_file_B = f"{B_name}/{B_name}_ADDF_TS_list.log"
            ts_blocks_B = extract_all_ts_blocks(ts_file_B)
        else:
            ts_blocks_B = []

        if A_tag == "EQ":
            eq_file_A = f"{A_name}/{A_name}_ADDF_EQ_list.log"
            eq_blocks_A = extract_all_blocks(eq_file_A, mode="EQ")
        else:
            eq_file_A = f"{A_name}/{A_name}_MIN.log"
            eq_blocks_A = extract_all_blocks(eq_file_A, mode="MIN")

        for ts_raw in ts_blocks_B:
            parsed_ts = parse_geometry_block(ts_raw)
            conn = parse_connection_line(ts_raw, B_name)
            if not conn: continue
            (_, i), (_, j) = conn

            for eq_raw in eq_blocks_A:
                if A_tag=="EQ":
                    k = int(re.search(r"# Geometry of EQ\s+(\d+)", eq_raw).group(1))
                    prod_key1 = f"{B_name}_EQ{i} ; {A_name}_EQ{k}"
                    prod_key2 = f"{B_name}_EQ{j} ; {A_name}_EQ{k}"
                else:
                    k = None
                    prod_key1 = f"{B_name}_EQ{i} ; {A_name}_MIN"
                    prod_key2 = f"{B_name}_EQ{j} ; {A_name}_MIN"

                eq1 = product_to_eq.get(prod_key1)
                eq2 = product_to_eq.get(prod_key2)
                if eq1 is None or eq2 is None:
                    print(f"Warning: missing mapping for {prod_key1} or {prod_key2}", file=sys.stderr)
                    continue

                total_energy = parsed_ts["energy"] + parse_geometry_block(eq_raw)["energy"]

                lines = [f"# Geometry of TS {ts_counter}"]
                coords = parsed_ts["coords"]
                if coords and coords[-1].startswith("CONNECTION"):
                    coords = coords[:-1]
                lines += coords
                lines.append(f"In original list connection : {B_name}_EQ{i} - {B_name}_EQ{j}")
                lines += parse_geometry_block(eq_raw)["coords"]
                if A_tag=="EQ":
                    lines.append(f"Additive vertex : {A_name}_EQ{k}")
                else:
                    lines.append(f"Additive vertex : {A_name}_MIN")
                lines.append(f"CONNECTION : {eq1} - {eq2}")
                lines.append(f"Energy    = {total_energy:.12f}")

                new_blocks.append("\n".join(lines))
                ts_counter += 1

    # ファイルに追記
    with open(output_ts_file, 'w') as f:
        f.write(existing_ts)
        f.write("\n\n")
        f.write("\n\n".join(new_blocks))


def main():
    if len(sys.argv) < 5:
        print("Usage: python MK_CRRM.py <original_EQ_list> <original_TS_list> <skipped_TS.log> <output_directory>")
        sys.exit(1)

    original_eq_file = sys.argv[1]
    original_ts_file = sys.argv[2]
    skipped_ts_file = sys.argv[3]
    output_directory = sys.argv[4]

    output_eq_file = f"{output_directory}/CRRM_EQ_list.log"
    output_ts_file = f"{output_directory}/CRRM_TS_list.log"

    mapping, processed_compounds = create_CRRM_EQ_list(original_eq_file, skipped_ts_file, output_eq_file)
    replace_dc_in_ts_list(original_ts_file, skipped_ts_file, output_eq_file, output_ts_file)
    
    starting_ts_counter = compute_starting_ts_counter(original_ts_file)
    append_cartesian_tslist_entries(
        output_eq_file, 
        output_ts_file, 
        starting_ts_counter,
)

    print("CRRM_EQ_list と CRRM_TS_list が作成されました。")
    print("Mapping:", mapping)

if __name__ == "__main__":
    main()

