process SLIVAR_EXPR {
    tag "$meta.id"
    label 'process_single'

    // slivar-rs, the Rust port of slivar (https://github.com/dmorais/Slivar-rs), BIOINFO-274, as in
    // snv-post-processing (BIOINFO-268). On this module's expressions it gives slivar 0.3.1's tags
    // (docs/journal.md). Ferlab's image (Ferlab-Ste-Justine/nextflow-docker-images) installs it as
    // `slivar` too. Pinned to a release tag; explicitly qualified with docker.io/ so
    // nextflow.config's global `docker.registry = 'quay.io'` doesn't rewrite it into a quay.io
    // reference that doesn't exist.
    container 'docker.io/ferlabcrsj/slivar-rs:0.3.0'

    input:
    tuple val(meta), path(vcf), path(tbi), path(ped)
    path(js)

    output:
    tuple val(meta), path("*.vcf.gz"), emit: vcf
    path("versions.yml")            , emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    #!/bin/bash -eo pipefail

    slivar expr \\
        --vcf ${vcf} \\
        --ped ${ped} \\
        --js ${js} \\
        ${args} \\
        -o ${prefix}.vcf.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        slivar-rs: \$(slivar --version 2>&1 | sed 's/^slivar-rs //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    #!/bin/bash -eo pipefail
    echo "" | gzip > ${prefix}.vcf.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        slivar-rs: \$(slivar --version 2>&1 | sed 's/^slivar-rs //')
    END_VERSIONS
    """
}
