package sa.beauti;

import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Set;

import beast.base.core.BEASTInterface;
import beast.base.core.Input;
import beast.base.evolution.alignment.Taxon;
import beast.base.evolution.alignment.TaxonSet;
import beast.base.evolution.tree.Tree;
import beast.base.inference.Distribution;
import beast.base.inference.Logger;
import beast.base.inference.Operator;
import beast.base.inference.State;
import beast.base.inference.StateNode;
import beast.base.inference.distribution.OneOnX;
import beastfx.app.beauti.PriorListInputEditor;
import beastfx.app.beauti.PriorProvider;
import beastfx.app.inputeditor.BEASTObjectPanel;
import beastfx.app.inputeditor.BeautiDoc;
import beastfx.app.inputeditor.TaxonSetDialog;
import beastfx.app.util.Alert;
import sa.evolution.operators.SampledNodeDateRandomWalker;
import sa.math.distributions.SAMRCAPrior;

public class SAMRCAPriorProvider implements PriorProvider {

	@Override
	public List<Distribution> createDistribution(BeautiDoc doc) {
    	SAMRCAPrior prior = new SAMRCAPrior();
        try {

            List<Tree> trees = new ArrayList<>();
            doc.scrubAll(true, false);
            State state = (State) doc.pluginmap.get("state");
            for (StateNode node : state.stateNodeInput.get()) {
                if (node instanceof Tree) { // && ((Tree) node).m_initial.get() != null) {
                    trees.add((Tree) node);
                }
            }
            int treeIndex = 0;
            if (trees.size() > 1) {
                String[] treeIDs = new String[trees.size()];
                for (int j = 0; j < treeIDs.length; j++) {
                    treeIDs[j] = trees.get(j).getID();
                }
                String treeID = (String) Alert.showInputDialog(null, "Select a tree", "MRCA selector", Alert.QUESTION_MESSAGE, null, treeIDs, trees.get(0));
                treeIndex = 0;
                while (treeIndex < treeIDs.length && !treeIDs[treeIndex].equals(treeID)) {
                	treeIndex++;
                }
                if (treeIndex == treeIDs.length) {
                	treeIndex = -1;
                }
            }
            if (treeIndex < 0) {
                return null;
            }
            prior.treeInput.setValue(trees.get(treeIndex), prior);
            TaxonSet taxonSet = new TaxonSet();

            TaxonSetDialog dlg = new TaxonSetDialog(taxonSet, getTaxonCandidates(prior, doc), doc);
            if (!dlg.showDialog() || dlg.taxonSet.getID() == null || dlg.taxonSet.getID().trim().equals("")) {
                return null;
            }
            taxonSet = dlg.taxonSet;
            if (taxonSet.taxonsetInput.get().size() == 0) {
            	Alert.showMessageDialog(doc.beauti, "At least one taxon should be included in the taxon set",
            			"Error specifying taxon set", Alert.ERROR_MESSAGE);
            	return null;
            }
            int i = 1;
            String id = taxonSet.getID();
            while (doc.pluginmap.containsKey(taxonSet.getID()) && doc.pluginmap.get(taxonSet.getID()) != taxonSet) {
            	taxonSet.setID(id + i);
            	i++;
            }
            BEASTObjectPanel.addPluginToMap(taxonSet, doc);
            prior.taxonsetInput.setValue(taxonSet, prior);
            prior.setID(taxonSet.getID() + ".prior");
            // this sets up the type
            prior.distInput.setValue(new OneOnX(), prior);
            // this removes the parametric distribution
            prior.distInput.setValue(null, prior);

            Logger logger = (Logger) doc.pluginmap.get("tracelog");
            logger.loggersInput.setValue(prior, logger);
        } catch (Exception e) {
            // TODO: handle exception
        }
        List<Distribution> selectedPlugins = new ArrayList<>();
        selectedPlugins.add(prior);
        PriorListInputEditor.addCollapsedID(prior.getID());
        return selectedPlugins;
    }

	
	/* expect args to be TaxonSet, Distribution, tree partition (if any) */
	@Override
	public List<Distribution> createDistribution(BeautiDoc doc, List<Object> args) {
		SAMRCAPrior prior = new SAMRCAPrior();
        TaxonSet taxonSet = (TaxonSet) args.get(0);
        BEASTObjectPanel.addPluginToMap(taxonSet, doc);
        prior.taxonsetInput.setValue(taxonSet, prior);
        prior.setID(taxonSet.getID() + ".prior");
        // this removes the parametric distribution
        prior.distInput.setValue(args.get(1), prior);

        Logger logger = (Logger) doc.pluginmap.get("tracelog");
        logger.loggersInput.setValue(prior, logger);

        if (args.size() <= 2) {
            doc.scrubAll(true, false);
            State state = (State) doc.pluginmap.get("state");
            for (StateNode node : state.stateNodeInput.get()) {
                if (node instanceof Tree) { 
    	            prior.treeInput.setValue(node, prior);
    	            break;
                }
            }
        } else {
        	Object tree = doc.pluginmap.get("Tree.t:" + args.get(2));
            prior.treeInput.setValue(tree, prior);
        }
        
        List<Distribution> selectedPlugins = new ArrayList<>();
        selectedPlugins.add(prior);
        return selectedPlugins;
	}
	
	@Override
	public String getDescription() {
		return "Sampled Ancestors MRCA prior";
	}

	/**
	 * What the tips-only checkbox of the editor of this prior does, also for a script of BEAUti (the command
	 * mrca NAME tipsonly kind='Sampled Ancestors MRCA prior'): the operator on the ages of the tips of the taxon
	 * set is SampledNodeDateRandomWalker, which moves a sampled ancestor with the node it is on, and not
	 * TipDatesRandomWalker, which is not valid for trees with sampled ancestors. It is the method setTipsOnly of
	 * PriorProvider where BEAUti has one, and is not marked as overriding it, so that the package also builds
	 * with a BEAUti that has none.
	 */
	public void setTipsOnly(Distribution distribution, boolean tipsOnly, BeautiDoc doc) {
		SAMRCAPrior prior = (SAMRCAPrior) distribution;
		TaxonSet taxonset = prior.taxonsetInput.get();
		// an operator may be there already: the checkbox is ticked and cleared, and the set may be renamed
		SampledNodeDateRandomWalker operator = null;
		for (BEASTInterface o : taxonset.getOutputs()) {
			if (o instanceof SampledNodeDateRandomWalker) {
				operator = (SampledNodeDateRandomWalker) o;
			}
		}
		if (tipsOnly) {
			taxonset.initAndValidate();
			if (operator == null) {
				operator = new SampledNodeDateRandomWalker();
				operator.initByName("tree", prior.treeInput.get(), "taxonset", taxonset, "windowSize", 1.0, "weight", 1.0);
			}
			operator.setID("tipDatesSampler." + taxonset.getID());
			doc.mcmc.get().setInputValue("operator", operator);
		} else if (operator != null) {
			Object o = doc.mcmc.get().getInput("operator");
			if (o instanceof Input<?>) {
				@SuppressWarnings("unchecked")
				List<Operator> operators = ((Input<List<Operator>>) o).get();
				operators.remove(operator);
			}
		}
	}


    private Set<Taxon> getTaxonCandidates(SAMRCAPrior prior, BeautiDoc doc) {
        Set<Taxon> candidates = new HashSet<>();
        Tree tree = prior.treeInput.get();
        String [] taxa = null;
        if (tree.m_taxonset.get() != null) {
        	try {
            	TaxonSet set = tree.m_taxonset.get();
        		set.initAndValidate();
            	taxa = set.asStringList().toArray(new String[0]);
        	} catch (Exception e) {
            	taxa = prior.treeInput.get().getTaxaNames();
			}
        } else {
        	taxa = prior.treeInput.get().getTaxaNames();
        }
        
        for (String taxon : taxa) {
            candidates.add(doc.getTaxon(taxon));
        }
        return candidates;
    }

}
