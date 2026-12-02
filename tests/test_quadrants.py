"""Default quadrant figures: full-source partitions, honest missing gates and adaptive layouts."""
from pathlib import Path
from types import SimpleNamespace
import copy,json,sys,tempfile,unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd
import cytometry as c
import cytometry_matched as matched


class Quadrants(unittest.TestCase):
    def cfg(self,n=1):
        args=c.create_parser().parse_args(['--use-q','--export-subpanels','--figure-style','figure2','--figure-jobs','1'])
        table=pd.DataFrame([dict(group='g'+str(i),treatment='Condition '+str(i)) for i in range(n)])
        cfg=c.build_config(args,table,{},dict(A='FITC-A',B='PE-A'),None)
        cfg['plot'].update(max_points_per_panel=32,dpi=100)
        return cfg

    def item(self,group='g0',sample='sample',repeat=1):
        # Include negative compensated values, equality to each threshold, and double positives.
        return dict(sample=sample,group_code=group,label=group,x=np.tile([-1,0,0,1,1,2],repeat),
                    y=np.tile([1,0,-1,0,2,3],repeat),xgate=0.,ygate=0.,source_event=np.arange(6*repeat)+10)

    def test_full_source_partition_boundary_equality_and_configured_cutoffs(self):
        cfg=self.cfg();cfg['statistics'].update(min_positive_events=2,min_percent_total=30.)
        item=self.item();before=copy.deepcopy(item)
        f=c.quadrant_measurements([item],'A','B',cfg).set_index('quadrant')
        np.testing.assert_array_equal(f.loc[['Q1','Q2','Q3','Q4'],'n_events'],[1,2,2,1])
        self.assertAlmostEqual(f.percent_total.sum(),100.)
        self.assertEqual(f.staining_eligible.to_dict(),dict(Q1=False,Q2=True,Q3=True,Q4=False))
        np.testing.assert_array_equal(before['x'],item['x']);np.testing.assert_array_equal(before['y'],item['y'])
        self.assertTrue(f.p_value.isna().all() and f.p_adjusted_bh.isna().all())

    def test_condition_means_weight_tubes_not_events(self):
        a=self.item(sample='small');b=self.item(sample='large',repeat=100)
        b['x']=np.ones(600);b['y']=np.ones(600)
        f=c.quadrant_measurements([a,b],'A','B',self.cfg())
        out=c.quadrant_condition_summaries(f).set_index('quadrant')
        self.assertAlmostEqual(out.loc['Q2','value'],(100/3+100)/2)
        self.assertNotAlmostEqual(out.loc['Q2','value'],100*602/606)
        self.assertAlmostEqual(out.value.sum(),100.)
        self.assertTrue(out.n_samples.eq(2).all())
        single=c.quadrant_condition_summaries(f[f['sample'].eq('small')])
        self.assertTrue(single.sd_percent_total.isna().all())

    def test_missing_gate_empty_and_nonfinite_are_unavailable_not_zero(self):
        for change,status in [({'ygate':np.nan},'missing_control_threshold'),
                              ({'x':np.array([]),'y':np.array([])},'empty_parent'),
                              ({'x':np.array([np.nan,0,0,1,1,2])},'nonfinite_parent_signal')]:
            item={**self.item(),**change}
            f=c.quadrant_measurements([item],'A','B',self.cfg())
            self.assertTrue(f.status.eq(status).all());self.assertTrue(f.n_events.isna().all())
            self.assertTrue(f.percent_total.isna().all());self.assertFalse(f.staining_eligible.any())
        f=c.quadrant_measurements([self.item(sample='valid'),{**self.item(sample='missing'),'ygate':np.nan}],'A','B',self.cfg())
        summary=c.quadrant_condition_summaries(f)
        self.assertTrue(summary.value.isna().all());self.assertTrue(summary.n_available_samples.eq(1).all())

    def test_one_through_seven_conditions_have_shared_scales_four_percentages_and_legible_axes(self):
        for n in range(1,8):
            with self.subTest(n=n):
                cfg=self.cfg(n);items=[self.item('g'+str(i),'s'+str(i),repeat=20) for i in range(n)]
                allaxes=[];scale=[];source=[]
                for fig,name,records,legend in c.quadrant_figures(items,'A','B',cfg,'quadrants_A_B','Example'):
                    try:
                        fig.canvas.draw();renderer=fig.canvas.get_renderer()
                        axes=[a for a in fig.axes if a.get_gid()=='marker_quadrants'];allaxes.extend(a._condition_code for a in axes)
                        self.assertLessEqual(len(axes),6)
                        for ax in axes:
                            texts=[t for t in ax.texts if t.get_gid()=='quadrant_percentage']
                            self.assertEqual(len(texts),4)
                            self.assertTrue(all(t.get_bbox_patch() is None for t in texts))
                            boxes=[t.get_window_extent(renderer) for t in texts]
                            self.assertFalse(any(a.overlaps(b) for i,a in enumerate(boxes) for b in boxes[i+1:]))
                            self.assertGreater(ax.bbox.height/fig.dpi,1.9)
                            scale.append((ax.get_xlim(),ax.get_ylim(),ax.collections[0].norm.vmax))
                        source.extend(r for r in records if r['record_type']=='quadrant_sample')
                    finally:c.plt.close(fig)
                self.assertEqual(allaxes,['g'+str(i) for i in range(n)])
                self.assertTrue(all(s==scale[0] for s in scale))
                self.assertTrue(pd.DataFrame(source).groupby('sample').n_events.sum().eq(120).all())

    def test_pair_renderer_uses_native_total_gates_and_selected_groups_without_mutation(self):
        cfg=self.cfg(2);cfg['markers']['C']='APC-A';samples=[]
        for i in range(3):
            samples.append(SimpleNamespace(sample_id='s'+str(i),group='g'+str(i),
                linear={'FITC-A':np.arange(9.),'PE-A':np.arange(9.)[::-1],'APC-A':np.arange(9.)},
                masks={'Total':np.arange(9)>1}))
        class Writer:
            def __init__(self,out):self.output=out;self.saved=[]
            def save(self,fig,name,legend):
                self.saved.append((name,pd.DataFrame([r for ax in fig.axes for r in getattr(ax,'_figure_data',[])])))
                c.plt.close(fig)
        with tempfile.TemporaryDirectory() as folder:
            writer=Writer(Path(folder));before=copy.deepcopy(samples)
            c.marker_quadrant_figures(samples,cfg,dict(A=3.,B=3.,C=4.),writer,batch='latest')
            self.assertEqual(len(writer.saved),3)
            f=pd.read_csv(Path(folder)/'tables/marker_pair_quadrants.csv')
            self.assertEqual(set(f.group_code),{'g0','g1'});self.assertTrue(f.batch.eq('latest').all())
            self.assertTrue(f.groupby(['sample','x_marker','y_marker']).n_events.sum().eq(7).all())
            for old,new in zip(before,samples):np.testing.assert_array_equal(old.linear['FITC-A'],new.linear['FITC-A'])
            cfg['markers']={'A':'FITC-A'};writer.saved=[]
            c.marker_quadrant_figures(samples,cfg,dict(A=3.),writer);self.assertFalse(writer.saved)

    def test_real_writer_exports_values_legends_and_individual_panels(self):
        cfg=self.cfg(2)
        with tempfile.TemporaryDirectory() as folder:
            output=Path(folder)
            for name in ['plots','tables']:(output/name).mkdir()
            with c.PdfPages(output/'report.pdf') as pdf:
                writer=c.PlotWriter(output,cfg,pdf)
                for fig,name,_,legend in c.quadrant_figures([self.item('g0','s0'),self.item('g1','s1')],'A','B',cfg,'quadrants_A_B','Example'):
                    writer.save(fig,name,legend=legend)
                writer.finish()
            data=pd.read_csv(output/'plots/quadrants_A_B.csv',low_memory=False)
            self.assertTrue(data.p_value.isna().all())
            self.assertTrue(data.p_adjusted_bh.isna().all())
            self.assertTrue({'pairwise_test','bh_family'}.isdisjoint(data.record_type))
            counts=data[data.record_type.eq('quadrant_sample')]
            self.assertEqual(len(counts),8);self.assertAlmostEqual(counts.percent_total.sum(),200.)
            for ext in ['png','pdf','csv']:self.assertTrue((output/'plots'/('quadrants_A_B.'+ext)).is_file())
            self.assertTrue((output/'plots/quadrants_A_B/subpanels.csv').is_file())
            self.assertIn('total singlets',(output/'legends/quadrants_A_B.txt').read_text())
            self.assertEqual(writer.layout_rows[0]['paper_layout'],'standalone_marker_quadrants')
            for key in ['semantic_label_overlaps','panel_title_overlaps','all_text_clipped']:
                self.assertEqual(writer.layout_rows[0][key],0,(key,writer.layout_rows[0]))

    def test_matched_uses_total_antibody_gate_and_keeps_missing_control_unavailable(self):
        args=c.create_parser().parse_args([])
        manifest=dict(panel=[dict(marker='GFP',channel='FITC-A',role='reporter'),dict(marker='PDL1',channel='PE-Cy7-A',role='marker')],
                      analysis_views=[dict(name='IFNg0',condition_codes=['g0','g1'])])
        views={};thresholds=[]
        for g in ['g0','g1']:
            item=self.item(g,g);gate=0. if g=='g0' else np.nan
            views[g]=dict(row=dict(sample=g,file=g+'.fcs'),reporter=item['x'],antibody=item['y'],r_gate=0.,a_gate=gate,cond_gate=1000.,source_event=item['source_event'])
            thresholds.extend([dict(sample=g,marker='GFP_above_no_DOX',parent='Total',control='no_dox'),dict(sample=g,marker='PDL1',parent='Total',control='matched' if g=='g0' else None)])
        for fig,name,records,legend in matched.quadrant_pages(args,manifest,views,pd.DataFrame(thresholds),c):
            try:
                self.assertEqual(name,'quadrants_GFP_PDL1_IFNg0');self.assertIn('not validated GFP-specific',legend)
                f=pd.DataFrame(records);part=f[f.record_type.eq('quadrant_sample')]
                self.assertAlmostEqual(part[part.group_code.eq('g0')].percent_total.sum(),100.)
                self.assertTrue(part[part.group_code.eq('g0')].y_threshold_linear.eq(0).all())
                self.assertTrue(part[part.group_code.eq('g1')].percent_total.isna().all())
                ax=next(ax for ax in fig.axes if getattr(ax,'_condition_code','')=='g1')
                self.assertFalse(any(t.get_gid()=='quadrant_percentage' for t in ax.texts))
            finally:c.plt.close(fig)

if __name__=='__main__':unittest.main()
