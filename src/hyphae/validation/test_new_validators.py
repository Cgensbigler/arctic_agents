from hyphae.validation.validator_domain_kmers import validate as kmer
from hyphae.validation.validator_gc_concordance import validate as gc
from hyphae.validation.validator_domain_topology import build_graph, validate as topo
from hyphae.validation.validator_te_presence import validate as te

def test_new_validator_contracts():
    outputs=[kmer(['PF1','PF2','PF3'],{('PF1','PF2')},.75),gc(.5,[.5,.51,.49]),topo(['PF1','PF2'],build_graph([['PF1','PF2']])),te(1,4,100,100,.02)]
    for item in outputs:
        assert item['vote'] in {-1,0,1}
        assert all(value == value for value in item.values() if isinstance(value,float))
