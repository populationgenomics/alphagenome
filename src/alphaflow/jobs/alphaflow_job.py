from cpg_flow import resources
from cpg_utils import hail_batch

from alphaflow.scripts import alphagenome_bedgraph_plotter_js


def main():
    batch_instance = hail_batch.get_batch()
    reference = hail_batch.fasta_res_group(batch_instance)
    alphaflow_job = batch_instance.new_job('alphaflow_job')
    alphaflow_job.image('australia-southeast1-docker.pkg.dev/cpg-common/images-dev/alphaflow:PR_1')
    job_res = resources.STANDARD.request_resources(
        ncpu=2,
        storage_gb=10,
        mem_gb=10,
    )
    job_res.set_to_job(alphaflow_job)

    cmd = f'python3  {alphagenome_bedgraph_plotter_js.__file__}\
        --var_file gs://cpg-kidgen-test/alphagenome/100_genes.tsv\
        --output_root gs://cpg-kidgen-test/alphagenome/100_genes_test\
        --genome_fasta {reference.base}'
    alphaflow_job.command(cmd)
    batch_instance.run()


if __name__ == '__main__':
    main()
