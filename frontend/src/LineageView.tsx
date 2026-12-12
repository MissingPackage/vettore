import { useMemo } from "react";
import type { SequenceData } from "./api";
import type { Doc } from "./documents";
import { buildLineage, lineageDepth, lineageText, type LineageNode } from "./lineage";
import { useCopyText } from "./cloning/useCopyText";
import "./history.css";

function Row({ node, onReopen }: {
  node: LineageNode;
  onReopen: (data: SequenceData, from: string) => void;
}) {
  return (
    <li className="vt-lineage-node" data-testid="lineage-node" data-depth={node.depth}>
      <div className="vt-lineage-row">
        <span className="vt-lineage-name">{node.name}</span>
        <span className="vt-lineage-size">{node.size}</span>
        <span className="vt-lineage-step">{node.operation}</span>
        {node.usedBy && (
          <span className="vt-lineage-used">used by {node.usedBy}</span>
        )}
        {node.time && <span className="vt-lineage-time">{node.time}</span>}
        {/* The file name, not where it was: a lineage must not carry the lab's folders to
            whoever receives the construct, so the saved file holds the name alone. */}
        {node.file && (
          <span className="vt-lineage-file" data-testid="lineage-file">from {node.file}</span>
        )}
        {node.depth > 0 && node.data && (
          <button
            className="bp3-button bp3-small bp3-minimal"
            data-testid="lineage-open-snapshot"
            title={`Open “${node.name}” as it was when this step ran`}
            onClick={() => onReopen(node.data as SequenceData, `the lineage of “${node.name}”`)}
          >
            Open the snapshot
          </button>
        )}
        {node.dropped && (
          <span className="vt-lineage-gone" data-testid="lineage-no-snapshot">
            no copy was kept in the file
          </span>
        )}
      </div>
      {node.detail && <div className="vt-lineage-detail">{node.detail}</div>}
      {node.children.length > 0 && (
        <ul className="vt-lineage-children">
          {node.children.map((child) => (
            <Row key={child.id} node={child} onReopen={onReopen} />
          ))}
        </ul>
      )}
    </li>
  );
}

/** The Lineage tab: the document, and the tree of what it was made from (S6.1). */
export default function LineageView({ doc, data, onReopen }: {
  doc: Doc;
  /** The document as it is now, for the size of the root. */
  data: SequenceData | undefined;
  onReopen: (data: SequenceData, from: string) => void;
}) {
  const tree = useMemo(() => buildLineage(doc, data), [doc, data]);
  const { copy, fallbackDialog } = useCopyText();

  const steps = lineageDepth(tree);
  return (
    <div className="vt-history vt-lineage" data-testid="lineage-view">
      <h2>Lineage of “{doc.name}”</h2>
      <p className="vt-history-intro">
        {tree.children.length
          ? `Where this construct came from, ${steps === 1 ? "one step" : `${steps} steps`} back. `
            + "Each line is a document as it was when the step below it ran, with the name of "
            + "the file it came from: open the snapshot to see it exactly as it was then."
          : "This document was not made from other documents in Vettore, so there is nothing "
            + "above it yet. A cloning step keeps a copy of everything it was run on, and that "
            + "is what builds this tree."}
      </p>
      <ul className="vt-lineage-tree">
        <Row node={tree} onReopen={onReopen} />
      </ul>
      {tree.children.length > 0 && (
        <button
          className="bp3-button bp3-small"
          data-testid="lineage-copy"
          onClick={() => copy(lineageText(tree), "Copy the lineage")}
        >
          Copy the lineage
        </button>
      )}
      {fallbackDialog}
    </div>
  );
}
