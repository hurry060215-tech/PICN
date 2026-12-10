"""Metadata contracts for candidate H evidence; no formula or biological ranking is fitted."""
TIERS={
    'ligand_rna':('sender_ligand_assay',),
    'expression_cooccurrence':('sender_ligand_assay','receiver_receptor_assay','cooccurrence_definition'),
    'ligand_activity_receptor_function':('ligand_activity_assay','receiver_function_assay','context_match_evidence')}


def validate_evidence(record):
    kind=record['tier']
    if kind not in TIERS:raise ValueError('Unknown H evidence class')
    for key in ('sender','receiver','edge_context_id','sample_keys','unit','source','transform','comparison_operator','Y_comparison_operator','column_scale','measurement_time','normalization','aggregation_unit',*TIERS[kind]):
        if not record.get(key):raise ValueError(f'Missing {key}')
    if not isinstance(record['sample_keys'],list) or any(not isinstance(k,str) or not k.strip() for k in record['sample_keys']):
        raise ValueError('Explicit sample keys are required')
    if kind=='ligand_activity_receptor_function' and any(str(record[k]).strip().upper()=='UNKNOWN' for k in TIERS[kind]):
        raise ValueError('Missing functional evidence for E3')
    if record['comparison_operator']!=record['Y_comparison_operator']:
        raise ValueError('H and Y must have a common sample contrast')
    if len(record['sample_keys'])!=len(set(record['sample_keys'])):
        raise ValueError('Duplicate sample keys')
    if kind!='ligand_activity_receptor_function' and record.get('functional_transmission_confirmed'):
        raise ValueError('Expression proxies cannot certify functional transmission')
    if kind=='ligand_activity_receptor_function' and record.get('receiver_function_assay') in ('RNA detection','UNKNOWN'):
        raise ValueError('Need an actual functional evidence source')
    return kind
