# Shared container invocation. Same binds as yy/protein_dna/af3_screen_n100_rho0.6: stock
# AlphaFast, so the code is the one baked into the image and nothing is mounted over it.
run_container() {
    singularity exec --nv \
        --bind "${DB_DIR}:/data/db" \
        --bind "${WEIGHTS_DIR}:/data/weights" \
        --bind "${IN_DIR}:/data/af_input" \
        --bind "${OUT_DIR}:/data/af_output" \
        "${SIF}" "$@"
}
