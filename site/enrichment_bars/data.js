/* Values transcribed from the user's 1 December 2026 screenshots, not new ORA. */
(function(root){
const data={id:'reported-enrichment-20261201-v1',provenance:'Reported adjusted P values and hit counts from the two screenshots supplied on 2026-12-01; precision retained as shown. No enrichment analysis rerun.',
 groups:[
  {id:'ca1_up',population:'Shared CA1',title:'Shared CA1 · upregulated DEGs',direction:'up',color:'#347e7a',background:'Common FDR-eligible pooled background: 13,126 genes; full eligible term families and BH correction, as reported.'},
  {id:'ca1_down',population:'Shared CA1',title:'Shared CA1 · downregulated DEGs',direction:'down',color:'#76558d',background:'Common FDR-eligible pooled background: 13,126 genes; full eligible term families and BH correction, as reported.'},
  {id:'in_c6',population:'Inhibitory C6',title:'Inhibitory C6 · downregulated DEGs (exploratory)',direction:'down',color:'#76558d',background:'Exploratory ORA using a reconstructed expressed-gene background. Original tested universe unavailable; background sensitivity only.'}
 ],
 rows:[
  {id:'ca1_up_adhesion',group:'ca1_up',resource:'SynGO',term:'Synapse adhesion',hits:10,adjusted_p:2.18e-6,reported_q:'2.18 × 10^-6'},
  {id:'ca1_up_organization',group:'ca1_up',resource:'SynGO',term:'Synapse organization',hits:26,adjusted_p:7.5e-6,reported_q:'7.5 × 10^-6'},
  {id:'ca1_down_organization',group:'ca1_down',resource:'SynGO',term:'Synapse organization',hits:24,adjusted_p:.00201,reported_q:'0.00201'},
  {id:'ca1_down_dendrite',group:'ca1_down',resource:'GO',term:'Dendrite development',hits:22,adjusted_p:.00274,reported_q:'0.00274'},
  {id:'ca1_down_ecm',group:'ca1_down',resource:'Reactome',term:'ECM proteoglycans',hits:5,adjusted_p:.0167,reported_q:'0.0167'},
  {id:'ca1_down_eph',group:'ca1_down',resource:'Reactome',term:'Eph/ephrin signaling',hits:5,adjusted_p:.0383,reported_q:'0.0383'},
  {id:'in_c6_adhesion',group:'in_c6',resource:'GO',term:'Cell–cell adhesion',hits:6,adjusted_p:.0370,reported_q:'0.0370'},
  {id:'in_c6_homophilic',group:'in_c6',resource:'GO',term:'Homophilic adhesion',hits:4,adjusted_p:.0228,reported_q:'0.0228'},
  {id:'in_c6_chemotaxis',group:'in_c6',resource:'GO',term:'Negative chemotaxis',hits:3,adjusted_p:.0313,reported_q:'0.0313'},
  {id:'in_c6_projection',group:'in_c6',resource:'GO',term:'Neuron-projection regulation',hits:6,adjusted_p:.0370,reported_q:'0.0370'}
 ],
 notes:{ca1:'These are enrichments of the reported shared superficial/deep DEG lists, not a superficial-versus-deep contrast or a genotype × sublayer test. The supplied report describes 564 shared genes (562 same direction); this report-specific list does not replace the saved volcano fits.',in_c1:'No corrected ORA term was supported for inhibitory C1 in the supplied available-list/background sensitivity. Gene-level examples are not pathway-enrichment P values and are not plotted as enrichment bars.',in_c6:'Original parent SST-enriched C6: 22 DEGs, including 18 downregulated genes. The displayed terms overlap in gene membership and are not independent mechanisms or evidence of stronger inhibition. Canonical term IDs and the complete original universe were not supplied.'}};
if(typeof module!=='undefined')module.exports=data;root.SATB2_ENRICHMENT_BARS=data;
})(typeof window==='undefined'?globalThis:window);
