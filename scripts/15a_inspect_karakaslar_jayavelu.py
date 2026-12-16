import os

candidates = [
    r"C:\omics_data_repos",
    r"C:\Users\guoch\OneDrive\03-仓储\09_大件",
    r"E:\\",
    r"E:\omics_data_repos",
    r"D:\omics_data_repos",
]
for root in candidates:
    if os.path.exists(root):
        items = sorted(os.listdir(root))
        print(f"=== {root} ({len(items)} items) ===")
        for target in ["NPM1_2025_Karakaslar", "Jayavelu_2022_EGAD00001008484", "Clinseq_AML", "AML_StateSpace_2025"]:
            if target in items:
                p = os.path.join(root, target)
                print(f"  FOUND: {p}")
                for dp, _, fns in os.walk(p):
                    for fn in sorted(fns)[:25]:
                        fp = os.path.join(dp, fn)
                        print(f"     {os.path.relpath(fp, p):72s} ({os.path.getsize(fp)/1e6:7.2f} MB)")
        if root == r"E:\\":
            print("  E:\\ top dirs:", items[:30])
