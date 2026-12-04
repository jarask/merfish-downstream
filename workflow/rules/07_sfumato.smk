# Step 7 (optional, sfumato.enabled=true): SFUMATO segmentation-free analysis.
# Runs directly on the raw barcodes (no segmentation): exports a transcript CSV,
# writes a SFUMATO JSON config from the snakemake config and runs the upstream
# pipeline (preprocess + GPU BGM) from a local clone of ale2sia-g/SFUMATO.

SFUMATO_REPO = SFUMATO.get("repo_path", "tools/SFUMATO")

# Clone the upstream SFUMATO repo once (skipped when repo_path already exists).
rule sfumato_setup:
    output:
        ready=f"{SFUMATO_DIR}/.repo_ready",
    params:
        repo=SFUMATO_REPO,
        commit=SFUMATO.get("repo_commit", "main"),
        url=SFUMATO.get("repo_url", "https://github.com/ale2sia-g/SFUMATO.git"),
    shell:
        r"""
        if [ -f "{params.repo}/run_sfumato.py" ]; then
            echo "SFUMATO repo already present at {params.repo}"
        else
            mkdir -p "$(dirname "{params.repo}")"
            git clone "{params.url}" "{params.repo}"
            git -C "{params.repo}" checkout "{params.commit}"
        fi
        mkdir -p "{SFUMATO_DIR}"
        touch "{output.ready}"
        """

rule sfumato:
    input:
        barcodes=BARCODES_CSV,
        ready=f"{SFUMATO_DIR}/.repo_ready",
    output:
        results=directory(f"{SFUMATO_DIR}/results"),
        # consumed by the tissuumaps rule (barcodes.csv annotation columns)
        ann=f"{SFUMATO_DIR}/transcripts_sfumato.csv",
        plots=directory(f"{PLOTS}/sfumato"),
    params:
        repo=SFUMATO_REPO,
    script:
        os.path.join(SCRIPTS, "sfumato.py")
