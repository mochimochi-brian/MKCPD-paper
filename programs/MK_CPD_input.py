#!/home5/Brian/anaconda3/envs/homcloud/bin/python
import sys
import ast

def parse_file(file_path):
    """
    ファイルから "EQ_vertex_data", "modified_TS_edge_data", "Triangle_data" の3部を読み込み、
    辞書 {キー: リスト} として返す。
    ファイルは、各セクションが「<キー名>:」の行で始まり、その後にリスト表現が続く形式とする。
    """
    data = {}
    current_key = None
    lines_for_key = []
    with open(file_path, 'r', encoding='utf-8') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.endswith(':'):
                if current_key is not None and lines_for_key:
                    try:
                        data[current_key] = ast.literal_eval(" ".join(lines_for_key))
                    except Exception as e:
                        print(f"Error parsing section {current_key} in {file_path}: {e}")
                        sys.exit(1)
                    lines_for_key = []
                current_key = line[:-1]
            else:
                lines_for_key.append(line)
        if current_key is not None and lines_for_key:
            try:
                data[current_key] = ast.literal_eval(" ".join(lines_for_key))
            except Exception as e:
                print(f"Error parsing section {current_key} in {file_path}: {e}")
                sys.exit(1)
    return data

def build_simplex_sets(data):
    """
    各次元ごとに、単体の識別キー（0次: (vertex,), 1次: (min(v1,v2), max(v1,v2)), 
    2次: ソートしたタプル）を集合として返す。
    """
    vertices = set()
    edges = set()
    triangles = set()
    
    if "EQ_vertex_data" in data:
        for vertex_entry in data["EQ_vertex_data"]:
            try:
                v = int(vertex_entry[0])
            except:
                v = int(str(vertex_entry[0]))
            vertices.add((v,))
    if "modified_TS_edge_data" in data:
        for edge_entry in data["modified_TS_edge_data"]:
            try:
                v1 = int(edge_entry[1])
                v2 = int(edge_entry[2])
            except:
                v1 = int(str(edge_entry[1]))
                v2 = int(str(edge_entry[2]))
            edges.add(tuple(sorted([v1, v2])))
    if "Triangle_data" in data:
        for tri_entry in data["Triangle_data"]:
            try:
                verts = [int(v) for v in tri_entry[0]]
            except:
                verts = [int(str(v)) for v in tri_entry[0]]
            triangles.add(tuple(sorted(verts)))
    return vertices, edges, triangles

def process_and_output(data1, simplex_sets2):
    """
    data1: file1 のパース済み辞書
    simplex_sets2: file2 の各次元の単体集合 (vertices, edges, triangles)
    
    file1 の各単体について、file2 にもあれば n=0、file1 にのみなら n=1 を設定し、
    各単体データを (dim, birth, n, verticesリスト) のタプルとして格納します。
    その後、birth の昇順にソートし、新たに通し番号 m を付与して出力文字列を返します。
    """
    
    entries = []  # (dim, birth, n, verticesリスト)
    
    vertices2, edges2, triangles2 = simplex_sets2

    # 0次元: EQ_vertex_data
    if "EQ_vertex_data" in data1:
        for entry in data1["EQ_vertex_data"]:
            try:
                v = int(entry[0])
            except:
                v = int(str(entry[0]))
            birth = entry[1]
            key = (v,)
            n = 0 if key in vertices2 else 1
            entries.append((0, birth, n, [v]))
    
    # 1次元: modified_TS_edge_data
    if "modified_TS_edge_data" in data1:
        for entry in data1["modified_TS_edge_data"]:
            birth = entry[0]
            try:
                v1 = int(entry[1])
                v2 = int(entry[2])
            except:
                v1 = int(str(entry[1]))
                v2 = int(str(entry[2]))
            key = tuple(sorted([v1, v2]))
            n = 0 if key in edges2 else 1
            entries.append((1, birth, n, [key[0], key[1]]))
    
    # 2次元: Triangle_data
    if "Triangle_data" in data1:
        for entry in data1["Triangle_data"]:
            birth = entry[1]
            try:
                verts = [int(v) for v in entry[0]]
            except:
                verts = [int(str(v)) for v in entry[0]]
            key = tuple(sorted(verts))
            n = 0 if key in triangles2 else 1
            entries.append((2, birth, n, [key[0], key[1], key[2]]))
    
    # birth の値で昇順にソート
    sorted_entries = sorted(entries, key=lambda x: float(x[1]))
    num_rungs = len(sorted_entries)

    header = [
        "! Type: Cech",
        "! DivisionMode: EqualDivision",
        f"! NumRungs: {num_rungs}",
        "! Left: 0.2",
        f"! Right: {num_rungs}",
        "! Squared: 0",
        "! Thresholds:",
        "! HeaderEnd:",
        "# dim birth n m v_0 .. v_dim"
    ]
    output_lines = header[:]
    # ソート後に新たな通し番号 m を付与して行を生成
    for m, (dim, birth, n, vertices) in enumerate(sorted_entries):
        vertices_str = " ".join(str(v) for v in vertices)
        line = f"{dim} {birth} {n} {m} {vertices_str}"
        output_lines.append(line)
    
    return "\n".join(output_lines)

def main():
    if len(sys.argv) != 3:
        print("使い方: python MK_CPD_imput.py file1.txt file2.txt")
        sys.exit(1)
        
    file1 = sys.argv[1]
    file2 = sys.argv[2]
    
    data1 = parse_file(file1)
    data2 = parse_file(file2)
    
    simplex_sets2 = build_simplex_sets(data2)
    
    output_text = process_and_output(data1, simplex_sets2)
    
    output_file = "CPD_input.txt"
    with open(output_file, 'w', encoding='utf-8') as f:
        f.write(output_text)
    print(f"CPD入力ファイルを {output_file} に出力しました。")

if __name__ == "__main__":
    main()

