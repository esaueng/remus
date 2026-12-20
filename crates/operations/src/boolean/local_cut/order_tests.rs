//! Check shell order and refusals against a direct scan of the boundary uses.

use super::{ShellSlot, Use, shell_order};

type Node = (ShellSlot, Vec<Use>);

fn by_scan(nodes: &[Node]) -> Result<Vec<usize>, &'static str> {
    for (_, edges) in nodes {
        for edge in edges {
            if nodes.iter().filter(|(_, uses)| uses.contains(edge)).count() > 2 {
                return Err("local cut: blank boundary use shared by more than two faces");
            }
        }
    }
    let mut queue = std::collections::VecDeque::from([0]);
    let mut seen = vec![false; nodes.len()];
    seen[0] = true;
    let mut order = Vec::new();
    while let Some(current) = queue.pop_front() {
        order.push(current);
        for edge in &nodes[current].1 {
            let count = nodes
                .iter()
                .zip(&seen)
                .filter(|(_, visited)| **visited)
                .flat_map(|((_, uses), _)| uses)
                .filter(|usage| *usage == edge)
                .count();
            if count == 1 {
                for (next, (_, uses)) in nodes.iter().enumerate() {
                    if !seen[next] && uses.contains(edge) {
                        seen[next] = true;
                        queue.push_back(next);
                    }
                }
            }
        }
    }
    if order.len() != nodes.len() {
        return Err("local cut: blank boundary is not one connected shell");
    }
    Ok(order)
}

#[test]
fn shell_order_matches_scan_including_seams_and_refusals() {
    // Every combination of three faces, including repeated uses before
    // and after crossing to the neighbouring face, and both wire orders.
    let loops: &[&[usize]] = &[
        &[0],
        &[1],
        &[2],
        &[0, 1],
        &[1, 0],
        &[2, 0],
        &[1, 2],
        &[1, 0, 1],
        &[0, 0, 2],
        &[2, 1, 0, 2],
    ];
    for a in loops {
        for b in loops {
            for c in loops {
                let nodes: Vec<Node> = [a, b, c]
                    .iter()
                    .enumerate()
                    .map(|(i, edges)| {
                        (
                            ShellSlot::Spliced(i),
                            edges.iter().copied().map(Use::Spliced).collect(),
                        )
                    })
                    .collect();
                let actual = shell_order(&nodes)
                    .map(|order| {
                        order
                            .into_iter()
                            .map(|slot| match slot {
                                ShellSlot::Spliced(i) => i,
                                ShellSlot::Source(_) => usize::MAX,
                            })
                            .collect::<Vec<_>>()
                    })
                    .map_err(|error| match error {
                        crate::OperationsError::InvalidInput { reason } => reason,
                        other => other.to_string(),
                    });
                assert_eq!(actual, by_scan(&nodes).map_err(str::to_owned), "{nodes:?}");
            }
        }
    }
}
