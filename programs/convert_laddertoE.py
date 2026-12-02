import sys

def parse_file2(file2_path):
    """
    ファイル2をパースして、mの値をキー、birthの値を値とする辞書を作成する。
    さらに、ヘッダの NumRungs の値をキーとし、birthの最大値＋10 のエントリを追加する。
    """
    mapping = {}
    header_passed = False
    num_rungs = None  # ヘッダから NumRungs を格納する変数

    with open(file2_path, 'r') as f:
        for line in f:
            line = line.strip()
            # ヘッダ部のパース
            if line.startswith("!"):
                # NumRungs を検出したら取り出す
                if line.startswith("! NumRungs:"):
                    try:
                        num_rungs = int(line.split(":", 1)[1].strip())
                    except ValueError:
                        pass
                continue

            # データ部への突入を検出
            if line.startswith("#"):
                header_passed = True
                continue
            if not header_passed or line == "":
                continue

            # データ行のパース
            tokens = line.split()
            if len(tokens) < 4:
                continue
            try:
                birth_val = float(tokens[1])  # birth の値
                m_val    = int(tokens[3])     # m の値
                mapping[m_val] = birth_val
            except ValueError:
                continue

    # ヘッダから取得した num_rungs があれば、
    # mapping に birth の最大値＋10 を追加
    if num_rungs is not None and mapping:
        max_birth = max(mapping.values())
        mapping[num_rungs] = max_birth + 10

    print("Mapping dictionary:", mapping)
    return mapping


def parse_file1_and_replace(file1_path, mapping):
    """
    ファイル1をパースし、インデックス0～3の各値（すべてmの値）を、
    mapping を参照して対応する birth の値に置換する。
    またヘッダ中の NumRungs と Right の値も同様に置き換える。
    """
    output_lines = []
    header_lines = []
    data_started = False

    with open(file1_path, 'r') as f:
        for line in f:
            line_strip = line.rstrip('\n')
            
            # ヘッダ部
            if not data_started:
                # NumRungs を置換
                if line_strip.startswith("! NumRungs:"):
                    _, val_str = line_strip.split(":", 1)
                    m_val = int(val_str.strip())
                    if m_val in mapping:
                        header_lines.append(f"! NumRungs: {mapping[m_val]}")
                    else:
                        header_lines.append(line_strip)
                    continue

                # Right を置換
                if line_strip.startswith("! Right:"):
                    _, val_str = line_strip.split(":", 1)
                    m_val = int(val_str.strip())
                    if m_val in mapping:
                        header_lines.append(f"! Right: {mapping[m_val]}")
                    else:
                        header_lines.append(line_strip)
                    continue

                # それ以外のヘッダ行はそのまま
                header_lines.append(line_strip)
                if line_strip.strip() == "! HeaderEnd:":
                    data_started = True
                continue

            # データ部
            if line_strip.strip() == "":
                continue
            tokens = line_strip.split()
            if len(tokens) < 5:
                continue

            new_tokens = []
            # 0～3列は m→birth に置換
            for i in range(4):
                try:
                    m_value = int(tokens[i])
                    if m_value in mapping:
                        new_tokens.append(str(mapping[m_value]))
                    else:
                        new_tokens.append(tokens[i])
                except ValueError:
                    new_tokens.append(tokens[i])
            # 4列目はそのまま
            new_tokens.append(tokens[4])
            output_lines.append(" ".join(new_tokens))

    # ヘッダ＋置換後データを連結して返す
    return header_lines + output_lines


def main(file1_path, file2_path, output_file_path):
    mapping = parse_file2(file2_path)
    if not mapping:
        print("ファイル2から有効なマッピングが見つかりませんでした。")
        return
    new_file_lines = parse_file1_and_replace(file1_path, mapping)
    with open(output_file_path, 'w') as f:
        for line in new_file_lines:
            f.write(line + "\n")
    print(f"置換後のファイルを {output_file_path} に出力しました。")

if __name__ == "__main__":
    if len(sys.argv) < 4:
        print("使い方: python energy_replace.py <file1> <file2> <output_file>")
    else:
        file1_path = sys.argv[1]
        file2_path = sys.argv[2]
        output_file_path = sys.argv[3]
        main(file1_path, file2_path, output_file_path)

