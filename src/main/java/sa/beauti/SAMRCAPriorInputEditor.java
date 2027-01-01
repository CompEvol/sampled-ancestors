package sa.beauti;


import java.lang.reflect.InvocationTargetException;
import java.util.List;

import beast.base.core.BEASTInterface;
import beast.base.core.Input;
import beast.base.evolution.alignment.TaxonSet;
import beast.base.inference.Operator;
import beastfx.app.inputeditor.BeautiDoc;
import beastfx.app.inputeditor.BooleanInputEditor;
import beastfx.app.inputeditor.InputEditor;
import beastfx.app.inputeditor.MRCAPriorInputEditor;
import javafx.scene.Node;
import javafx.scene.control.CheckBox;
import javafx.scene.layout.HBox;
import sa.evolution.operators.SampledNodeDateRandomWalker;
import sa.math.distributions.SAMRCAPrior;

public class SAMRCAPriorInputEditor extends MRCAPriorInputEditor {

	public SAMRCAPriorInputEditor(BeautiDoc doc) {
		super(doc);
	}

	public SAMRCAPriorInputEditor() {
		super();
	}

	@Override
	public Class<?> type() {
		return SAMRCAPrior.class;
	}
    
    public InputEditor createTipsonlyEditor() throws NoSuchMethodException, SecurityException, ClassNotFoundException, InstantiationException, IllegalAccessException, IllegalArgumentException, InvocationTargetException {
    	doc.beautiConfig.suppressBEASTObjects.add(SampledNodeDateRandomWalker.class.getName() + ".taxonset");
        BooleanInputEditor e = new BooleanInputEditor (doc) {

			@Override
        	public void init(Input<?> input, BEASTInterface beastObject, int itemNr, ExpandOption isExpandOption,
        			boolean addButtons) {
        		super.init(input, beastObject, itemNr, isExpandOption, addButtons);
        		for (Node o1 : getChildren()) {
        			if (o1 instanceof HBox) {
	            		for (Node o : ((HBox)o1).getChildren()) {
		        			if (o instanceof CheckBox) {
		        				((CheckBox)o).setOnAction(e -> {
				                	CheckBox src = (CheckBox) e.getSource();
			        				SAMRCAPrior prior = (SAMRCAPrior) m_beastObject;
			        				prior.onlyUseTipsInput.setValue(src.isSelected(), prior);
				                	if (src.isSelected()) {
				                		enableTipSampling();
				                	} else {
				                		disableTipSampling(m_beastObject, doc);
				                	}
		        				});
		        			}
		    			}
		    		}
		    	}
			}
        };

        SAMRCAPrior prior = (SAMRCAPrior) m_beastObject;
        Input<?> input = prior.onlyUseTipsInput;
        e.init(input, prior, -1, ExpandOption.FALSE, false);
        return e;
    }

    public class NoEditor extends InputEditor.Base {
		@Override
		public Class<?> type() {
			return null;
		}
    }
    
    public InputEditor createTreeEditor() {
    	return new NoEditor();
    }

    public InputEditor createMonophyleticEditor() {
    	return new NoEditor();
    }

    public InputEditor createTaxonsetEditor() {
    	return new NoEditor();
    }
    
    // the operator on the ages of the tips is added and removed by the provider, as for a script of BEAUti
    private void enableTipSampling() {
    	new SAMRCAPriorProvider().setTipsOnly((SAMRCAPrior) m_beastObject, true, doc);
	}

	private static void disableTipSampling(BEASTInterface m_beastObject, BeautiDoc doc) {
    	new SAMRCAPriorProvider().setTipsOnly((SAMRCAPrior) m_beastObject, false, doc);
	}

}
