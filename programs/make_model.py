import os
import itertools


def is_valid(a, b, c, d, e, f):
    # 条件: a<d, b<d, b<f, c<f, c<e, a<e, b<c
    return (a < d and b < d and
            b < f and c < f and
            c < e and a < e and
            b < c)


def main():
    base = os.getcwd()  # 作成先はカレントディレクトリ

    # 0～5 の数字を重複なく割り当てた組み合わせから条件を満たすものを抽出
    assignments = [
        (a, b, c, d, e, f)
        for a, b, c, d, e, f in itertools.permutations(range(6), 6)
        if is_valid(a, b, c, d, e, f)
    ]

    for a, b, c, d, e, f in assignments:
        dirname = f"{a}_{b}_{c}_{d}_{e}_{f}"
        dirpath = os.path.join(base, dirname)
        part_dir = os.path.join(dirpath, "PART")
        os.makedirs(part_dir, exist_ok=True)

        # MODEL_EQ_list.log を書き込む (EQ0, EQ1 の情報のみ)
        model_eq_content = f"""# Geometry of EQ 0, SYMMETRY = X
TEST
Energy = {b}

# Geometry of EQ 1, SYMMETRY = X
TEST
Energy = {c}
"""
        with open(os.path.join(part_dir, "MODEL_EQ_list.log"), 'w') as eq_file:
            eq_file.write(model_eq_content)

        # MODEL_TS_list.log を書き込む (TS0 の情報のみ)
        model_ts_content = f"""# Geometry of TS 0,
TEST
Energy = {f}
CONNECTION : 0 - 1
"""
        with open(os.path.join(part_dir, "MODEL_TS_list.log"), 'w') as ts_file:
            ts_file.write(model_ts_content)

        # CRRM_EQ_list.log を書き込む
        eq_content = f"""# Geometry of EQ 0, SYMMETRY = X
TEST
Energy = {b}

# Geometry of EQ 1, SYMMETRY = X
TEST
Energy = {c}

# Geometry of EQ 2, SYMMETRY = X
TEST
Energy = {a}
"""
        with open(os.path.join(dirpath, "CRRM_EQ_list.log"), 'w') as eq_file2:
            eq_file2.write(eq_content)

        # CRRM_TS_list.log を書き込む
        ts_content = f"""# Geometry of TS 0,
TEST
Energy = {f}
CONNECTION : 0 - 1

# Geometry of TS 1,
TEST
Energy = {d}
CONNECTION : 0 - 2

# Geometry of TS 2
TEST
Energy = {e}
CONNECTION : 1 - 2
"""
        with open(os.path.join(dirpath, "CRRM_TS_list.log"), 'w') as ts_file2:
            ts_file2.write(ts_content)

    print(f"作成したディレクトリ数 (PART のみ): {len(assignments)}")


if __name__ == "__main__":
    main()
