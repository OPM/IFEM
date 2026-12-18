//==============================================================================
//!
//! \file TestASMs2D.C
//!
//! \date Feb 14 2018
//!
//! \author Arne Morten Kvarving / SINTEF
//!
//! \brief Tests for structured 2D spline FE models.
//!
//==============================================================================

#include "ASMSquare.h"
#include "ASMTrap.h"
#include "ASM2DTests.h"
#include "IntegrationPointCounter.h"
#include "Function.h"
#include "MPC.h"

#include <algorithm>
#include <array>
#include <set>

namespace {

//! \brief A scalar function which is not the same at every time.
class VaryingFunc : public RealFunc
{
public:
  //! \brief Returns \e false, the function varying in time.
  bool isConstant() const override { return false; }

protected:
  //! \brief Evaluates the function, which the tests do not look at.
  Real evaluate(const Vec3&) const override { return Real(0); }
};


class ASMdegenerate2D : public ASMs2D
{
public:
  explicit ASMdegenerate2D(int iedge)
  {
    // Create a degenerated patch where edge "iedge" is collapsed into a vertex
    std::stringstream geo; // -- Xi ----    --- Eta ----
    geo <<"200 1 0 0 2 0"<<" 2 2 0 0 1 1"<<" 2 2 0 0 1 1"<<" 0 0 ";
    switch (iedge) {
    case 1:
      geo <<"3 0 0 0 3 1\n"; // P3=P1
      break;
    case 2:
      geo <<"3 0 0 1 3 0\n"; // P4=P2
      break;
    case 3:
      geo <<"0 0 0 1 3 1\n"; // P2=P1
      break;
    case 4:
      geo <<"3 0 0 1 0 1\n"; // P4=P3
      break;
    default:
      geo <<"3 0 0 1 3 1\n";
      break;
    }
    REQUIRE(this->read(geo));
  }
};

}


TEST_CASE("TestASMs2D.BoundaryElements")
{
  ASM2DTests<ASMSquare>::BoundaryElements();
}


TEST_CASE("TestASMs2D.Collapse")
{
  for (int iedge = 1; iedge <= 4; iedge++)
  {
    ASMbase::resetNumbering();
    ASMdegenerate2D pch(iedge);
    REQUIRE(pch.uniformRefine(0,2));
    REQUIRE(pch.uniformRefine(1,1));
    REQUIRE(pch.generateFEMTopology());
    std::cout <<"Degenerating E"<< iedge << std::endl;
#ifdef SP_DEBUG
    pch.write(std::cout,0);
#endif
    REQUIRE(pch.collapseEdge(iedge));
  }
}


TEST_CASE("TestASMs2D.Connect")
{
  ASM2DTests<ASMSquare>::Connect(ASM::Spline);
}


TEST_CASE("TestASMs2D.ConstrainEdge")
{
  ASM2DTests<ASMSquare>::ConstrainEdge();
}


TEST_CASE("TestASMs2D.ConstrainEdgeOpen")
{
  ASM2DTests<ASMSquare>::ConstrainEdgeOpen();
}


TEST_CASE("TestASMs2D.ConstrainEdgeHalfOpen")
{
  ASM2DTests<ASMSquare>::ConstrainEdgeHalfOpen();
}


TEST_CASE("TestASMs2D.ConstrainEdgeHalfOpenLeftHanded")
{
  // The same square, modelled the other way round. The patch walks its v
  // backwards to correct for that, and an end point a condition gives up
  // is still the one the model names
  ASM2DTests<ASMSquareLH>::ConstrainEdgeHalfOpenSwapped();
}


TEST_CASE("TestASMs2D.ConstrainEdgeLocalHalfOpen")
{
  ASM2DTests<ASMSquare>::ConstrainEdgeLocalHalfOpen();
}


TEST_CASE("TestASMs2D.ConstrainEdgeLocalHalfOpenLeftHanded")
{
  ASM2DTests<ASMSquareLH>::ConstrainEdgeLocalHalfOpen();
}


TEST_CASE("TestASMs2D.ConstrainEdgeClampedLeftHanded")
{
  // A clamped edge fixes the line of nodes just inside it as well, and
  // the end point it gives up is the one the model names
  ASMbase::resetNumbering();
  ASMSquareC1LH pch;
  REQUIRE(pch.raiseOrder(1,1));
  REQUIRE(pch.uniformRefine(0,2));
  REQUIRE(pch.uniformRefine(1,2));
  REQUIRE(pch.generateFEMTopology());
  REQUIRE(pch.isSwapped());
  pch.constrainEdge(-1,ASM::OPEN_START,1001,0,1);

  CHECK_FALSE(pch.isFixed(pch.getCorner(-1,-1,1),1));
  CHECK(pch.isFixed(pch.getCorner(-1,1,1),1));
}


TEST_CASE("TestASMs2D.ElementConnectivities")
{
  const auto ref = std::array{
    std::array{-1,  1, -1,  2},
    std::array{ 0, -1, -1,  3},
    std::array{-1,  3,  0, -1},
    std::array{ 2, -1,  1, -1}
  };
  ASM2DTests<ASMSquare>::GetElementConnectivities(ref);
}


TEST_CASE("TestASMs2D.ElmNodes")
{
  const auto ref = std::array{
    std::array{0,1,3,4},
    std::array{1,2,4,5},
    std::array{3,4,6,7},
    std::array{4,5,7,8},
  };
  const auto ref_proj = std::array{
    std::array{0,1,2,4,5,6,8,9,10},
    std::array{1,2,3,5,6,7,9,10,11},
    std::array{4,5,6,8,9,10,12,13,14},
    std::array{5,6,7,9,10,11,13,14,15},
  };

  ASM2DTests<ASMSquare>::ElmNodes(ref, ref_proj);
}


TEST_CASE("TestASMs2D.GetElementCorners")
{
  ASM2DTests<ASMTrap<ASMs2D>>::GetElementCorners();
}


TEST_CASE("TestASMs2D.Write")
{
  ASM2DTests<ASMSquare>::Write(false);
}


TEST_CASE("TestASMs2D.QuadratureChange")
{
  checkQuadratureChange<ASMSquare>(2);
}


TEST_CASE("TestASMs2D.FlippedTies")
{
  MPCLess::compareSlaveDofOnly = true; // as the preprocessing has it

  // Follows a node from the constraint on it to the one it is written in
  // terms of, and the factor between the two
  auto&& resolve = [](const ASMbase& patch, int node)
  {
    double coeff = 1.0;
    std::set<int> seen;
    for (const MPC* mpc = patch.findMPC(node,1); mpc; mpc = patch.findMPC(node,1))
    {
      REQUIRE(seen.insert(node).second); // or the chain closes a loop
      REQUIRE(mpc->getNoMaster() == 1);
      coeff *= mpc->getMaster(0).coeff;
      node = mpc->getMaster(0).node;
    }
    return std::make_pair(node,coeff);
  };

  SECTION("Four nodes around a corner")
  {
    // Nodes 1 and 3 carry the quantity one way and 2 and 4 the other. The
    // fourth tie closes the circle, and both of the nodes it names are
    // written in terms of another one by then, whichever order they are
    // taken in. The four are one class all the same.
    std::array ties = { std::pair{1,2}, std::pair{4,3},
                        std::pair{3,2}, std::pair{4,1} };
    std::sort(ties.begin(),ties.end());
    do {
      ASMbase::resetNumbering();
      ASMSquare patch(1);
      REQUIRE(patch.generateFEMTopology());
      for (const std::pair<int,int>& tie : ties)
        patch.addFlippedTie(tie.first,patch,tie.second);
      REQUIRE(ASMbase::resolveFlippedTies({&patch}));

      const std::array sign = { 1.0, -1.0, 1.0, -1.0 };
      const std::pair<int,double> first = resolve(patch,1);
      for (int node = 2; node <= 4; node++)
      {
        const std::pair<int,double> here = resolve(patch,node);
        INFO("Node " << node << " of the ties "
             << ties[0].first <<"-"<< ties[0].second <<", "
             << ties[1].first <<"-"<< ties[1].second <<", "
             << ties[2].first <<"-"<< ties[2].second <<", "
             << ties[3].first <<"-"<< ties[3].second);
        REQUIRE(here.first == first.first);
        REQUIRE(here.second*first.second == sign[node-1]*sign[0]);
      }
      REQUIRE(patch.begin_BC() == patch.end_BC());
    } while (std::next_permutation(ties.begin(),ties.end()));
  }

  // The nodes the patch holds a homogeneous condition on
  auto&& fixedNodes = [](const ASMbase& patch)
  {
    std::set<int> fixed;
    for (ASMbase::BCVec::const_iterator bit = patch.begin_BC();
         bit != patch.end_BC(); ++bit)
      if (bit->CX == 0)
        fixed.insert(bit->node);
    return fixed;
  };

  SECTION("Three nodes around an edge")
  {
    // An odd number of nodes cannot carry the quantity one way and the other
    // in turn all the way round, so it has nowhere to go but zero
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    patch.addFlippedTie(1,patch,2);
    patch.addFlippedTie(2,patch,3);
    patch.addFlippedTie(3,patch,1);
    REQUIRE(ASMbase::resolveFlippedTies({&patch}));

    for (int node = 1; node <= 3; node++)
      REQUIRE(!patch.findMPC(node,1));
    REQUIRE(fixedNodes(patch) == std::set<int>{1,2,3});
  }

  SECTION("A fourth node joining the three")
  {
    // The three cannot but vanish, and the fourth is a multiple of them,
    // whether it is tied to them before or after the circle is closed
    const int extra = GENERATE(0,1,2,3);
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    const std::array ties = { std::pair{1,2}, std::pair{2,3}, std::pair{3,1} };
    for (int i = 0; i < 3; i++)
    {
      if (i == extra)
        patch.addFlippedTie(3,patch,4);
      patch.addFlippedTie(ties[i].first,patch,ties[i].second);
    }
    if (extra == 3)
      patch.addFlippedTie(3,patch,4);
    REQUIRE(ASMbase::resolveFlippedTies({&patch}));

    INFO("The tie to node 4 made as number " << extra+1);
    for (int node = 1; node <= 4; node++)
      REQUIRE(!patch.findMPC(node,1));
    REQUIRE(fixedNodes(patch) == std::set<int>{1,2,3,4});
  }

  SECTION("One node of the class held at zero")
  {
    // What holds for one of them holds for all, up to a sign that zero has
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    patch.fix(1,1);
    patch.addFlippedTie(2,patch,1);
    patch.addFlippedTie(3,patch,2);
    REQUIRE(ASMbase::resolveFlippedTies({&patch}));

    for (int node = 1; node <= 3; node++)
      REQUIRE(!patch.findMPC(node,1));
    REQUIRE(fixedNodes(patch) == std::set<int>{1,2,3});
  }

  SECTION("Nodes of the class tied to others already")
  {
    // Both ends of the tie are a slave already, of a constraint tying it to
    // a node the ties know nothing of. The quantity is carried by those two,
    // so the tie has to be made between them and not dropped.
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    REQUIRE(patch.add2PC(1,1,3,0,1.0));
    REQUIRE(patch.add2PC(2,1,4,0,1.0));
    patch.addFlippedTie(1,patch,2);
    REQUIRE(ASMbase::resolveFlippedTies({&patch}));

    REQUIRE(patch.begin_BC() == patch.end_BC());

    // Nodes 1 and 2 keep the constraints they had
    for (const std::pair<int,int>& had : { std::pair{1,3}, std::pair{2,4} })
    {
      const MPC* mpc = patch.findMPC(had.first,1);
      REQUIRE(mpc);
      REQUIRE(mpc->getNoMaster() == 1);
      REQUIRE(mpc->getMaster(0).node == had.second);
      REQUIRE(mpc->getMaster(0).coeff == 1.0);
    }

    // and the tie is made between the two the quantity ends up on
    const MPC* tie = patch.findMPC(3,1) ? patch.findMPC(3,1) : patch.findMPC(4,1);
    REQUIRE(tie);
    REQUIRE(tie->getNoMaster() == 1);
    REQUIRE(tie->getSlave().node + tie->getMaster(0).node == 7);
    REQUIRE(tie->getMaster(0).coeff == -1.0);
  }

  SECTION("Constraints closing a loop on a single patch")
  {
    // The cleanup of constraints closing a loop has to run for a model of
    // one patch as well, or resolveMPCchains() is given one to go round
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    REQUIRE(patch.add2PC(1,1,2,0,1.0));
    REQUIRE(patch.add2PC(2,1,1,0,-1.0));

    MPCSet allMPCs;
    REQUIRE(ASMbase::mergeAndGetAllMPCs({&patch},allMPCs));

    // u1 = u2 and u2 = -u1 leave the two of them no value but zero. The
    // second equation goes, and the first carries the zero to node 1.
    REQUIRE(fixedNodes(patch) == std::set<int>{2});
    REQUIRE(!patch.findMPC(2,1));
    const MPC* mpc = patch.findMPC(1,1);
    REQUIRE(mpc);
    REQUIRE(mpc->getNoMaster() == 1);
    REQUIRE(mpc->getMaster(0).node == 2);
  }

  SECTION("Ties of a patch that is cleared")
  {
    // A patch left out of the model is cleared before the numbering is made.
    // Its ties have to go with its nodes, or renumbering the model finds the
    // nodes they name missing and stops the preprocessing.
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    patch.addFlippedTie(1,patch,2);
    patch.clear();

    std::map<int,int> old2new = { {3,1}, {4,2} };
    REQUIRE(patch.renumberNodes(old2new,{},1));
  }

  SECTION("One node of the class given a value")
  {
    // The equation prescribing the value must be the one left alone, or the
    // tie is appended to it and the value it prescribes is not the given one
    const int given = GENERATE(1,2,3);
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    REQUIRE(patch.prescribe(given,1,7) == 0);
    patch.addFlippedTie(2,patch,1);
    patch.addFlippedTie(3,patch,2);
    REQUIRE(ASMbase::resolveFlippedTies({&patch}));

    INFO("The value given on node " << given);
    REQUIRE(patch.begin_BC() == patch.end_BC());

    const MPC* value = patch.findMPC(given,1);
    REQUIRE(value);
    REQUIRE(value->getNoMaster() == 0);
    REQUIRE(value->getSlave().coeff == 1.0);

    // The other two follow it, with the sign the ties give them
    const std::array sign = { 1.0, -1.0, 1.0 };
    for (int node = 1; node <= 3; node++)
      if (node != given)
      {
        const MPC* mpc = patch.findMPC(node,1);
        REQUIRE(mpc);
        REQUIRE(mpc->getNoMaster() == 1);
        REQUIRE(mpc->getMaster(0).node == given);
        REQUIRE(mpc->getMaster(0).coeff == sign[node-1]*sign[given-1]);
      }
  }

  SECTION("A chain into another component")
  {
    // The constraint on a tied node may be written in terms of a component
    // other than the one it carries itself, and it is that component the
    // quantity ends up on, and that component the tie is to be made to
    ASMbase::resetNumbering();
    ASMSquare patch(2);
    REQUIRE(patch.generateFEMTopology());
    MPC* cons = new MPC(1,1);
    REQUIRE(patch.addMPC(cons));
    REQUIRE(cons);
    cons->addMaster(3,2,1.0);
    patch.addFlippedTie(1,patch,2);
    REQUIRE(ASMbase::resolveFlippedTies({&patch}));

    REQUIRE(patch.begin_BC() == patch.end_BC());
    REQUIRE(!patch.findMPC(3,1)); // not the component the chain ends on
    const MPC* tie = patch.findMPC(3,2);
    REQUIRE(tie);
    REQUIRE(tie->getNoMaster() == 1);
    REQUIRE(tie->getMaster(0).node == 2);
    REQUIRE(tie->getMaster(0).dof == 1);
    REQUIRE(tie->getMaster(0).coeff == -1.0);
  }

  SECTION("A tie onto a node the constraints already reach")
  {
    // The node the tie would be written in terms of is written in terms of
    // the tied node itself. Making the tie closes a loop of constraints,
    // which resolveMPCchains() would follow until it ran out of stack.
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    MPC* cons = new MPC(1,1);
    REQUIRE(patch.addMPC(cons));
    REQUIRE(cons);
    cons->addMaster(2,1,1.0);
    cons->addMaster(3,1,1.0);
    patch.addFlippedTie(2,patch,1);

    // The two equations cannot both be written in terms of the other, and
    // reducing them to a pair that can is beyond this resolution
    MPCSet allMPCs;
    REQUIRE(!ASMbase::mergeAndGetAllMPCs({&patch},allMPCs));

    // Node 1 keeps the equation it had, and node 2 is left out of it
    REQUIRE(patch.begin_BC() == patch.end_BC());
    REQUIRE(!patch.findMPC(2,1));
    const MPC* mpc = patch.findMPC(1,1);
    REQUIRE(mpc);
    REQUIRE(mpc->getNoMaster() == 2);

    // and what is left of them is a chain that ends
    ASMbase::resolveMPCchains(allMPCs,{&patch});
    REQUIRE(mpc->getNoMaster() == 2);
  }

  SECTION("A tie onto a loop the constraints close already")
  {
    // The two equations say the same thing, and the cleanup of loops keeps
    // one of them. The tie is to be read against what that leaves, and not
    // against the loop, where both of its ends look held already.
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    REQUIRE(patch.add2PC(1,1,2,0,1.0));
    REQUIRE(patch.add2PC(2,1,1,0,1.0));
    patch.addFlippedTie(1,patch,2);

    MPCSet allMPCs;
    REQUIRE(ASMbase::mergeAndGetAllMPCs({&patch},allMPCs));

    // u1 = u2 and u1 = -u2 leave the two of them no value but zero
    REQUIRE(fixedNodes(patch) == std::set<int>{2});
    REQUIRE(!patch.findMPC(2,1));
    const MPC* mpc = patch.findMPC(1,1);
    REQUIRE(mpc);
    REQUIRE(mpc->getNoMaster() == 1);
    REQUIRE(mpc->getMaster(0).node == 2);
  }

  SECTION("A loop whose first equation the assembly leaves out")
  {
    // An equation on a slave that is fixed is left out of the assembly, so
    // the two do not close a loop after all. Dropping the second as
    // redundant would leave node 2 free of the zero it is to carry.
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    REQUIRE(patch.add2PC(1,1,2,0,1.0));
    REQUIRE(patch.add2PC(2,1,1,0,1.0));
    patch.fix(1,1); // a condition given after the two, which keeps them both

    MPCSet allMPCs;
    REQUIRE(ASMbase::mergeAndGetAllMPCs({&patch},allMPCs));

    // The equation on the fixed node is no part of the chains, so resolving
    // them does not take the two of them round a loop without an end
    REQUIRE(allMPCs.size() == 1);
    ASMbase::resolveMPCchains(allMPCs,{&patch});

    const MPC* mpc = patch.findMPC(2,1);
    REQUIRE(mpc);
    REQUIRE(mpc->getNoMaster() == 1);
    REQUIRE(mpc->getMaster(0).node == 1);
  }

  SECTION("A chain through a node that is fixed")
  {
    // The chain ends on the zero the fixed node holds, the equation written
    // on it being one the assembly leaves out
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    REQUIRE(patch.add2PC(2,1,4,0,1.0));
    REQUIRE(patch.add2PC(1,1,2,0,1.0));
    patch.fix(2,1); // a condition given after them, which keeps them both
    patch.addFlippedTie(1,patch,3);
    REQUIRE(ASMbase::resolveFlippedTies({&patch}));

    REQUIRE(fixedNodes(patch) == std::set<int>{2,3});
    REQUIRE(!patch.findMPC(3,1));
  }

  SECTION("A chain whose factor comes out zero")
  {
    // Two masters of one degree of freedom may cancel, leaving a factor of
    // zero which says the node is zero without naming one to carry it
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    MPC* cons = new MPC(1,1);
    REQUIRE(patch.addMPC(cons));
    REQUIRE(cons);
    cons->addMaster(3,1,1.0);
    cons->addMaster(3,1,-1.0);
    REQUIRE(cons->getNoMaster() == 1);
    REQUIRE(cons->getMaster(0).coeff == 0.0);
    patch.addFlippedTie(1,patch,2);
    REQUIRE(ASMbase::resolveFlippedTies({&patch}));

    // Node 2 carries the zero, and node 3 is left free
    REQUIRE(fixedNodes(patch) == std::set<int>{2});
    REQUIRE(!patch.findMPC(2,1));
    REQUIRE(!patch.findMPC(3,1));
  }

  SECTION("A tie whose factor is small")
  {
    // The factor is the whole of the equation, and dropping it for its size
    // would leave the node it is written on holding zero instead, both as
    // the tie is made and as another equation is resolved against it
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    REQUIRE(patch.add2PC(1,1,3,0,1.0e9));
    REQUIRE(patch.add2PC(4,1,3,0,1.0));
    patch.addFlippedTie(1,patch,2);

    MPCSet allMPCs;
    REQUIRE(ASMbase::mergeAndGetAllMPCs({&patch},allMPCs));

    REQUIRE(patch.begin_BC() == patch.end_BC());
    const MPC* tie = patch.findMPC(3,1);
    REQUIRE(tie);
    REQUIRE(tie->getNoMaster() == 1);
    REQUIRE(tie->getMaster(0).node == 2);
    REQUIRE(tie->getMaster(0).coeff == -1.0e-9);

    // and node 4 follows node 3 to where the tie takes it
    ASMbase::resolveMPCchains(allMPCs,{&patch});
    const MPC* mpc = patch.findMPC(4,1);
    REQUIRE(mpc);
    REQUIRE(mpc->getNoMaster() == 1);
    REQUIRE(mpc->getMaster(0).node == 2);
    REQUIRE(mpc->getMaster(0).coeff == -1.0e-9);
  }

  SECTION("A class whose chains all leave the model")
  {
    // Nothing of the class is left for the rest of it to be written in
    // terms of, so there is nothing to write
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    REQUIRE(patch.add2PC(1,1,97,0,1.0));
    REQUIRE(patch.add2PC(2,1,98,0,1.0));
    patch.addFlippedTie(1,patch,2);
    REQUIRE(ASMbase::resolveFlippedTies({&patch}));

    REQUIRE(patch.begin_BC() == patch.end_BC());
    REQUIRE(!patch.findMPC(97,1));
    REQUIRE(!patch.findMPC(98,1));
  }

  SECTION("Chains whose factors differ in sign alone")
  {
    // Two chains onto one node, carrying the quantity the two ways, leave
    // it no value but zero however large the factors along them are
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    REQUIRE(patch.add2PC(1,1,3,0,1.0e13));
    REQUIRE(patch.add2PC(2,1,3,0,1.0e13));
    patch.addFlippedTie(1,patch,2);
    REQUIRE(ASMbase::resolveFlippedTies({&patch}));

    REQUIRE(fixedNodes(patch) == std::set<int>{3});
    REQUIRE(!patch.findMPC(3,1));
  }

  SECTION("A tie onto a node an inactive equation reaches")
  {
    // The equation on the fixed node is left out of the assembly, so what
    // it is written in terms of is no dependency of anything, and the tie
    // the node it names needs does not close a loop after all
    ASMbase::resetNumbering();
    ASMSquare patch(2);
    REQUIRE(patch.generateFEMTopology());
    MPC* cons = new MPC(1,1);
    REQUIRE(patch.addMPC(cons));
    REQUIRE(cons);
    cons->addMaster(2,1,1.0);
    cons->addMaster(3,1,1.0);
    cons->addMaster(3,2,1.0); // terms of its own, which the chain stops at
    REQUIRE(patch.add2PC(2,1,4,0,1.0));
    patch.fix(2,1); // a condition given after it, which keeps the equation
    patch.addFlippedTie(4,patch,1);
    REQUIRE(ASMbase::resolveFlippedTies({&patch}));

    const MPC* tie = patch.findMPC(4,1);
    REQUIRE(tie);
    REQUIRE(tie->getNoMaster() == 1);
    REQUIRE(tie->getMaster(0).node == 1);
    REQUIRE(tie->getMaster(0).coeff == -1.0);
  }

  SECTION("A tie between two nodes written as zero")
  {
    // A node written as a constant zero and nothing else holds zero as
    // surely as a fixed one does, and a tie between two of them is met
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    for (int node = 1; node <= 2; node++)
    {
      MPC* zero = new MPC(node,1);
      REQUIRE(patch.addMPC(zero));
      REQUIRE(zero);
      REQUIRE(zero->getNoMaster() == 0);
    }
    patch.addFlippedTie(1,patch,2);
    REQUIRE(ASMbase::resolveFlippedTies({&patch}));

    // and neither of them is written in terms of the other
    REQUIRE(fixedNodes(patch) == std::set<int>{1,2});
    for (int node = 1; node <= 2; node++)
    {
      const MPC* mpc = patch.findMPC(node,1);
      REQUIRE(mpc);
      REQUIRE(mpc->getNoMaster() == 0);
    }
  }

  SECTION("A tie onto a master whose factor has cancelled")
  {
    // Two terms of one degree of freedom may cancel, leaving a master of
    // factor zero which the equation does not depend on after all
    ASMbase::resetNumbering();
    ASMSquare patch(2);
    REQUIRE(patch.generateFEMTopology());
    MPC* cons = new MPC(1,1);
    REQUIRE(patch.addMPC(cons));
    REQUIRE(cons);
    cons->addMaster(3,1,1.0);
    cons->addMaster(3,2,1.0); // terms of its own, which the chain stops at
    cons->addMaster(2,1,1.0);
    cons->addMaster(2,1,-1.0);
    REQUIRE(cons->getNoMaster() == 3);
    patch.addFlippedTie(2,patch,1);
    REQUIRE(ASMbase::resolveFlippedTies({&patch}));

    const MPC* tie = patch.findMPC(2,1);
    REQUIRE(tie);
    REQUIRE(tie->getNoMaster() == 1);
    REQUIRE(tie->getMaster(0).node == 1);
    REQUIRE(tie->getMaster(0).coeff == -1.0);
  }

  SECTION("A chain onto a component the node does not carry")
  {
    // The constraints may lead to a component outside the ones the node is
    // given, which is no place to write an equation of the class on
    ASMbase::resetNumbering();
    ASMSquare patch(2);
    REQUIRE(patch.generateFEMTopology());
    MPC* cons = new MPC(1,1);
    REQUIRE(patch.addMPC(cons));
    REQUIRE(cons);
    cons->addMaster(3,3,1.0);
    patch.addFlippedTie(1,patch,2);
    REQUIRE(!ASMbase::resolveFlippedTies({&patch}));

    REQUIRE(!patch.findMPC(3,3));
    REQUIRE(patch.begin_BC() == patch.end_BC());
  }

  SECTION("A zero onto a component the node does not carry")
  {
    // and no place to hold the zero of a class which has nowhere else to go
    ASMbase::resetNumbering();
    ASMSquare patch(2);
    REQUIRE(patch.generateFEMTopology());
    MPC* cons = new MPC(1,1);
    REQUIRE(patch.addMPC(cons));
    REQUIRE(cons);
    cons->addMaster(3,3,1.0);
    patch.fix(2,1); // which takes the whole of the class to zero
    patch.addFlippedTie(1,patch,2);
    REQUIRE(!ASMbase::resolveFlippedTies({&patch}));

    REQUIRE(fixedNodes(patch) == std::set<int>{2});
  }

  SECTION("A chain into a value a function gives later")
  {
    // An equation with a Dirichlet code is given its constant once the
    // functions are evaluated, so it holds a value of its own even where
    // the constant it carries at this point is still zero
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    REQUIRE(patch.add2PC(1,1,3,7,1.0));
    const MPC* given = patch.findMPC(1,1);
    REQUIRE(given);
    REQUIRE(given->getSlave().coeff == 0.0);
    patch.addFlippedTie(1,patch,2);
    REQUIRE(ASMbase::resolveFlippedTies({&patch}));

    // Node 1 keeps the equation, and node 2 is written in terms of it
    REQUIRE(patch.findMPC(1,1) == given);
    REQUIRE(given->getNoMaster() == 1);
    REQUIRE(given->getMaster(0).node == 3);
    const MPC* tie = patch.findMPC(2,1);
    REQUIRE(tie);
    REQUIRE(tie->getNoMaster() == 1);
    REQUIRE(tie->getMaster(0).node == 1);
    REQUIRE(tie->getMaster(0).coeff == -1.0);
  }

  SECTION("Chains resolved past a factor which has cancelled")
  {
    // A master of factor zero is no part of the equation it stands in, and
    // following it as one takes the resolution round a loop without an end
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    MPC* cons = new MPC(1,1);
    REQUIRE(patch.addMPC(cons));
    REQUIRE(cons);
    cons->addMaster(3,1,1.0);
    cons->addMaster(2,1,1.0);
    cons->addMaster(2,1,-1.0);
    REQUIRE(cons->getNoMaster() == 2);
    patch.addFlippedTie(2,patch,1);

    MPCSet allMPCs;
    REQUIRE(ASMbase::mergeAndGetAllMPCs({&patch},allMPCs));
    REQUIRE(cons->getNoMaster() == 1);

    ASMbase::resolveMPCchains(allMPCs,{&patch});
    REQUIRE(patch.begin_BC() == patch.end_BC());
    const MPC* tie = patch.findMPC(3,1);
    REQUIRE(tie);
    REQUIRE(tie->getNoMaster() == 1);
    REQUIRE(tie->getMaster(0).node == 2);
    REQUIRE(tie->getMaster(0).coeff == -1.0);
    REQUIRE(cons->getNoMaster() == 1);
    REQUIRE(cons->getMaster(0).node == 2);
    REQUIRE(cons->getMaster(0).coeff == -1.0);
  }

  SECTION("A contradictory loop on a component beyond the fields")
  {
    // The fixation codes reach the fields of the patch and no further, so a
    // multiplier left no value but zero is held there by an equation
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    REQUIRE(patch.addGlobalLagrangeMultipliers({5},2));
    const size_t lm = patch.getNodeIndex(5);
    REQUIRE(lm > 0);
    REQUIRE(patch.getNodalDOFs(lm) == 2);

    MPC* up = new MPC(5,2);
    REQUIRE(patch.addMPC(up));
    REQUIRE(up);
    up->addMaster(1,1,1.0);
    MPC* down = new MPC(1,1);
    REQUIRE(patch.addMPC(down));
    REQUIRE(down);
    down->addMaster(5,2,-1.0);

    MPCSet allMPCs;
    REQUIRE(ASMbase::mergeAndGetAllMPCs({&patch},allMPCs));

    const MPC* zero = patch.findMPC(5,2);
    REQUIRE(zero);
    REQUIRE(zero->getNoMaster() == 0);
    REQUIRE(zero->getSlave().coeff == 0.0);

    // and the other end of the loop is taken there by what is left of it
    const MPC* mpc = patch.findMPC(1,1);
    REQUIRE(mpc);
    REQUIRE(mpc->getNoMaster() == 1);
    REQUIRE(mpc->getMaster(0).node == 5);
  }

  SECTION("A contradictory loop on a component the node does not carry")
  {
    // which is nowhere to hold a zero, and nowhere to hold anything else
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    MPC* up = new MPC(1,2);
    REQUIRE(patch.addMPC(up));
    REQUIRE(up);
    up->addMaster(2,2,1.0);
    MPC* down = new MPC(2,2);
    REQUIRE(patch.addMPC(down));
    REQUIRE(down);
    down->addMaster(1,2,-1.0);

    MPCSet allMPCs;
    REQUIRE(!ASMbase::mergeAndGetAllMPCs({&patch},allMPCs));
  }

  SECTION("A zero on a component the node is not given")
  {
    // The node of a Lagrange multiplier carries the multipliers it is given
    // and no field of the patch, so a component within the fields is no
    // component of it and is nowhere to hold a zero either
    ASMbase::resetNumbering();
    ASMSquare patch(2);
    REQUIRE(patch.generateFEMTopology());
    REQUIRE(patch.addGlobalLagrangeMultipliers({5},1));
    const size_t lm = patch.getNodeIndex(5);
    REQUIRE(lm > 0);
    REQUIRE(patch.getNodalDOFs(lm) == 1);

    MPC* cons = new MPC(1,1);
    REQUIRE(patch.addMPC(cons));
    REQUIRE(cons);
    cons->addMaster(5,2,1.0);
    patch.fix(2,1); // which takes the whole of the class to zero
    patch.addFlippedTie(1,patch,2);
    REQUIRE(!ASMbase::resolveFlippedTies({&patch}));

    REQUIRE(fixedNodes(patch) == std::set<int>{2});
  }

  SECTION("A zero on a component beyond the fixation codes")
  {
    // The codes are one per component of a point in space, and a patch may
    // carry more fields than that. A zero on one of those is an equation.
    ASMbase::resetNumbering();
    ASMSquare patch(7);
    REQUIRE(patch.generateFEMTopology());
    MPC* cons = new MPC(1,1);
    REQUIRE(patch.addMPC(cons));
    REQUIRE(cons);
    cons->addMaster(3,7,1.0);
    patch.fix(2,1); // which takes the whole of the class to zero
    patch.addFlippedTie(1,patch,2);
    REQUIRE(ASMbase::resolveFlippedTies({&patch}));

    const MPC* zero = patch.findMPC(3,7);
    REQUIRE(zero);
    REQUIRE(zero->getNoMaster() == 0);
    REQUIRE(zero->getSlave().coeff == 0.0);
    REQUIRE(!patch.isFixed(3,7));
  }

  SECTION("A zero onto a component an equation writes as zero already")
  {
    // The equation holding it there is the one the class wants written, and
    // is no reason to refuse the ties
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    REQUIRE(patch.addGlobalLagrangeMultipliers({5},2));
    const size_t lm = patch.getNodeIndex(5);
    REQUIRE(lm > 0);
    REQUIRE(patch.getNodalDOFs(lm) == 2);

    MPC* zero = new MPC(5,2);
    REQUIRE(patch.addMPC(zero));
    REQUIRE(zero);
    MPC* cons = new MPC(1,1);
    REQUIRE(patch.addMPC(cons));
    REQUIRE(cons);
    cons->addMaster(5,2,1.0); // and node 1 has nowhere to go but zero with it
    patch.addFlippedTie(1,patch,2);
    REQUIRE(ASMbase::resolveFlippedTies({&patch}));

    REQUIRE(fixedNodes(patch) == std::set<int>{2});
    REQUIRE(patch.findMPC(5,2) == zero);
    REQUIRE(zero->getNoMaster() == 0);
  }

  SECTION("A tie onto a value a function gives later, past a fixed master")
  {
    // The constant of such an equation is still zero while the chains are
    // linked up, and the equation holds its slave all the same
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    REQUIRE(patch.add2PC(1,1,3,7,1.0));
    patch.fix(3,1); // leaving the function the only term of the equation
    patch.addFlippedTie(1,patch,2);

    MPCSet allMPCs;
    REQUIRE(ASMbase::mergeAndGetAllMPCs({&patch},allMPCs));
    ASMbase::resolveMPCchains(allMPCs,{&patch},true);

    const MPC* tie = patch.findMPC(2,1);
    REQUIRE(tie);
    REQUIRE(tie->getNoMaster() == 1);
    REQUIRE(tie->getMaster(0).node == 1);
    REQUIRE(tie->getMaster(0).coeff == -1.0);
  }

  SECTION("A loop over a value a function gives later")
  {
    // The two equations hold unless the function comes out zero, which is
    // not known at this point, so neither of them is dropped as redundant
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    REQUIRE(patch.add2PC(1,1,2,7,1.0));
    MPC* back = new MPC(2,1);
    REQUIRE(patch.addMPC(back));
    REQUIRE(back);
    back->addMaster(1,1,1.0);

    MPCSet allMPCs;
    REQUIRE(!ASMbase::mergeAndGetAllMPCs({&patch},allMPCs));

    REQUIRE(patch.findMPC(1,1));
    REQUIRE(patch.findMPC(2,1));
  }

  SECTION("A loop closed by a factor which has cancelled")
  {
    // A master of factor zero is no part of the equation it stands in, and
    // the loop the two equations close is only seen once it is taken out
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    MPC* cons = new MPC(1,1);
    REQUIRE(patch.addMPC(cons));
    REQUIRE(cons);
    cons->addMaster(2,1,1.0);
    cons->addMaster(3,1,1.0);
    cons->addMaster(3,1,-1.0);
    REQUIRE(cons->getNoMaster() == 2);
    MPC* back = new MPC(2,1);
    REQUIRE(patch.addMPC(back));
    REQUIRE(back);
    back->addMaster(1,1,1.0);

    MPCSet allMPCs;
    REQUIRE(ASMbase::mergeAndGetAllMPCs({&patch},allMPCs));
    REQUIRE(cons->getNoMaster() == 1);
    REQUIRE(!patch.findMPC(2,1)); // the half of the loop which says no more

    ASMbase::resolveMPCchains(allMPCs,{&patch});
    const MPC* mpc = patch.findMPC(1,1);
    REQUIRE(mpc);
    REQUIRE(mpc->getNoMaster() == 1);
    REQUIRE(mpc->getMaster(0).node == 2);
    REQUIRE(mpc->getMaster(0).coeff == 1.0);
  }

  SECTION("A zero on a component whose digits read as a fixed one")
  {
    // The fixation codes are addressed by a string of digits, and a
    // component beyond the six they hold is not the one its digits spell
    ASMbase::resetNumbering();
    ASMSquare patch(11);
    REQUIRE(patch.generateFEMTopology());
    MPC* cons = new MPC(1,1);
    REQUIRE(patch.addMPC(cons));
    REQUIRE(cons);
    cons->addMaster(3,11,1.0);
    patch.fix(3,1); // component 1 of the node the chain ends on, not 11
    patch.fix(2,1); // which takes the whole of the class to zero
    patch.addFlippedTie(1,patch,2);
    REQUIRE(ASMbase::resolveFlippedTies({&patch}));

    const MPC* zero = patch.findMPC(3,11);
    REQUIRE(zero);
    REQUIRE(zero->getNoMaster() == 0);
    REQUIRE(zero->getSlave().coeff == 0.0);
  }

  SECTION("A tie between two nodes given values which meet it")
  {
    // Two ends of a class may each be given a value of their own, and the
    // ties are met where the two are one quantity seen from either end
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    MPC* up = new MPC(1,1,2.0);
    REQUIRE(patch.addMPC(up));
    REQUIRE(up);
    MPC* down = new MPC(2,1,-2.0);
    REQUIRE(patch.addMPC(down));
    REQUIRE(down);
    patch.addFlippedTie(1,patch,2);
    REQUIRE(ASMbase::resolveFlippedTies({&patch}));

    // and neither of them is written in terms of the other
    REQUIRE(patch.findMPC(1,1) == up);
    REQUIRE(up->getNoMaster() == 0);
    REQUIRE(up->getSlave().coeff == 2.0);
    REQUIRE(patch.findMPC(2,1) == down);
    REQUIRE(down->getNoMaster() == 0);
    REQUIRE(down->getSlave().coeff == -2.0);
    REQUIRE(patch.begin_BC() == patch.end_BC());
  }

  SECTION("A tie between two nodes given values which do not")
  {
    // where the two values are of one sign the ties say they are not
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    MPC* up = new MPC(1,1,2.0);
    REQUIRE(patch.addMPC(up));
    REQUIRE(up);
    MPC* same = new MPC(2,1,2.0);
    REQUIRE(patch.addMPC(same));
    REQUIRE(same);
    patch.addFlippedTie(1,patch,2);
    REQUIRE(!ASMbase::resolveFlippedTies({&patch}));
  }

  SECTION("A tie the equations on its two ends say already")
  {
    // An equation of several terms holds its slave at no value of its own,
    // and two of them meet the ties where each is the other turned round
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    MPC* up = new MPC(1,1);
    REQUIRE(patch.addMPC(up));
    REQUIRE(up);
    up->addMaster(3,1,1.0);
    up->addMaster(4,1,2.0);
    MPC* down = new MPC(2,1);
    REQUIRE(patch.addMPC(down));
    REQUIRE(down);
    down->addMaster(3,1,-1.0);
    down->addMaster(4,1,-2.0);
    patch.addFlippedTie(1,patch,2);
    REQUIRE(ASMbase::resolveFlippedTies({&patch}));

    // and neither of them is written in terms of the other
    REQUIRE(patch.findMPC(1,1) == up);
    REQUIRE(up->getNoMaster() == 2);
    REQUIRE(patch.findMPC(2,1) == down);
    REQUIRE(down->getNoMaster() == 2);
    REQUIRE(patch.begin_BC() == patch.end_BC());
  }

  SECTION("A tie whose ends agree once a term held at zero is left out")
  {
    // A term on a degree of freedom fixed at zero carries nothing, and an
    // equation is written in the terms which carry something and no others
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    REQUIRE(patch.fix(4,1) == 0);
    MPC* up = new MPC(1,1);
    REQUIRE(patch.addMPC(up));
    REQUIRE(up);
    up->addMaster(3,1,1.0);
    up->addMaster(4,1,1.0);
    MPC* down = new MPC(2,1);
    REQUIRE(patch.addMPC(down));
    REQUIRE(down);
    down->addMaster(3,1,-1.0);
    patch.addFlippedTie(1,patch,2);
    REQUIRE(ASMbase::resolveFlippedTies({&patch}));

    // so both ends are written in terms of node 3 already, and the ties
    // between them ask for nothing the equations do not say
    REQUIRE(patch.findMPC(1,1) == up);
    REQUIRE(up->getNoMaster() == 2);
    REQUIRE(patch.findMPC(2,1) == down);
    REQUIRE(down->getNoMaster() == 1);
  }

  SECTION("A tie the equations on its two ends say but for a term at zero")
  {
    // where the term the one carries and the other does not stands on a
    // degree of freedom held at zero, and says nothing either way
    ASMbase::resetNumbering();
    ASMSquare patch(2);
    REQUIRE(patch.generateFEMTopology());
    REQUIRE(patch.fix(4,1) == 0);
    MPC* up = new MPC(1,1);
    REQUIRE(patch.addMPC(up));
    REQUIRE(up);
    up->addMaster(3,1,1.0);
    up->addMaster(3,2,2.0);
    up->addMaster(4,1,5.0);
    MPC* down = new MPC(2,1);
    REQUIRE(patch.addMPC(down));
    REQUIRE(down);
    down->addMaster(3,1,-1.0);
    down->addMaster(3,2,-2.0);
    patch.addFlippedTie(1,patch,2);
    REQUIRE(ASMbase::resolveFlippedTies({&patch}));

    // and neither of them is written in terms of the other
    REQUIRE(patch.findMPC(1,1) == up);
    REQUIRE(up->getNoMaster() == 3);
    REQUIRE(patch.findMPC(2,1) == down);
    REQUIRE(down->getNoMaster() == 2);
  }

  SECTION("A tie the equations on its two ends say a chain apart")
  {
    // What an equation says is what the equations on its terms say, and two
    // of them meet the ties where the one written out is the other turned
    ASMbase::resetNumbering();
    ASMSquare patch(2);
    REQUIRE(patch.generateFEMTopology());
    MPC* up = new MPC(1,1);
    REQUIRE(patch.addMPC(up));
    REQUIRE(up);
    up->addMaster(3,1,1.0);
    up->addMaster(3,2,1.0);
    MPC* down = new MPC(2,1);
    REQUIRE(patch.addMPC(down));
    REQUIRE(down);
    down->addMaster(4,1,-1.0);
    down->addMaster(4,2,-1.0);
    for (int dof = 1; dof <= 2; dof++)
    {
      MPC* step = new MPC(4,dof);
      REQUIRE(patch.addMPC(step));
      REQUIRE(step);
      step->addMaster(3,dof,1.0);
    }
    patch.addFlippedTie(1,patch,2);
    REQUIRE(ASMbase::resolveFlippedTies({&patch}));

    // and neither of them is written in terms of the other
    REQUIRE(patch.findMPC(1,1) == up);
    REQUIRE(up->getNoMaster() == 2);
    REQUIRE(patch.findMPC(2,1) == down);
    REQUIRE(down->getNoMaster() == 2);
  }

  SECTION("A tie the equations on its two ends say through another class")
  {
    // What the equation on an end comes to may rest on a constraint another
    // class of ties is to write, and the two are one quantity all the same.
    // The class holding the two ends is taken first, by the numbering.
    const bool held = GENERATE(true,false);
    const int first = held ? 1 : 3, second = held ? 3 : 1;
    ASMbase::resetNumbering();
    ASMSquare patch(2);
    REQUIRE(patch.generateFEMTopology());
    MPC* up = new MPC(first,1);
    REQUIRE(patch.addMPC(up));
    REQUIRE(up);
    up->addMaster(second,1,1.0);
    up->addMaster(second,2,1.0);
    MPC* down = new MPC(first+1,1);
    REQUIRE(patch.addMPC(down));
    REQUIRE(down);
    down->addMaster(second+1,1,1.0);
    down->addMaster(second,2,-1.0);
    patch.addFlippedTie(first,patch,first+1);
    patch.addFlippedTie(second,patch,second+1); // which is what meets it
    REQUIRE(ASMbase::resolveFlippedTies({&patch}));

    // and neither of the two ends is written in terms of the other
    REQUIRE(patch.findMPC(first,1) == up);
    REQUIRE(patch.findMPC(first+1,1) == down);
  }

  SECTION("A tie no other class of them meets")
  {
    // where nothing ties the one term of the two which differs
    ASMbase::resetNumbering();
    ASMSquare patch(2);
    REQUIRE(patch.generateFEMTopology());
    MPC* up = new MPC(1,1);
    REQUIRE(patch.addMPC(up));
    REQUIRE(up);
    up->addMaster(3,1,1.0);
    up->addMaster(3,2,1.0);
    MPC* down = new MPC(2,1);
    REQUIRE(patch.addMPC(down));
    REQUIRE(down);
    down->addMaster(4,1,1.0);
    down->addMaster(3,2,-1.0);
    patch.addFlippedTie(1,patch,2);
    REQUIRE(!ASMbase::resolveFlippedTies({&patch}));
  }

  SECTION("A tie the equations a chain apart do not say")
  {
    // where one step of the chain carries a factor the ties do not
    ASMbase::resetNumbering();
    ASMSquare patch(2);
    REQUIRE(patch.generateFEMTopology());
    MPC* up = new MPC(1,1);
    REQUIRE(patch.addMPC(up));
    REQUIRE(up);
    up->addMaster(3,1,1.0);
    up->addMaster(3,2,1.0);
    MPC* down = new MPC(2,1);
    REQUIRE(patch.addMPC(down));
    REQUIRE(down);
    down->addMaster(4,1,-1.0);
    down->addMaster(4,2,-1.0);
    for (int dof = 1; dof <= 2; dof++)
    {
      MPC* step = new MPC(4,dof);
      REQUIRE(patch.addMPC(step));
      REQUIRE(step);
      step->addMaster(3,dof,dof == 1 ? 1.0 : 2.0);
    }
    patch.addFlippedTie(1,patch,2);
    REQUIRE(!ASMbase::resolveFlippedTies({&patch}));
  }

  SECTION("A resolution which does not go through writes no constraint")
  {
    // One class of ties may be resolved and another not, and what the first
    // comes to is no part of the model until the whole of it is through
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    MPC* up = new MPC(1,1,2.0);
    REQUIRE(patch.addMPC(up));
    REQUIRE(up);
    MPC* same = new MPC(2,1,2.0);
    REQUIRE(patch.addMPC(same));
    REQUIRE(same);
    patch.addFlippedTie(1,patch,2); // which the two values do not meet
    patch.addFlippedTie(3,patch,4); // and which would be written out
    REQUIRE(!ASMbase::resolveFlippedTies({&patch}));
    REQUIRE(!patch.findMPC(3,1));
    REQUIRE(!patch.findMPC(4,1));
  }

  SECTION("A resolution which does not go through holds nothing at zero")
  {
    // nor is a degree of freedom the ties of one class leave no value but
    // zero held there while another class of them is refused
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    MPC* up = new MPC(1,1,2.0);
    REQUIRE(patch.addMPC(up));
    REQUIRE(up);
    MPC* same = new MPC(2,1,2.0);
    REQUIRE(patch.addMPC(same));
    REQUIRE(same);
    patch.fix(3,1);
    patch.addFlippedTie(1,patch,2); // which the two values do not meet
    patch.addFlippedTie(3,patch,4); // and which leaves node 4 at zero
    REQUIRE(!ASMbase::resolveFlippedTies({&patch}));
    REQUIRE(fixedNodes(patch) == std::set<int>{3});
    REQUIRE(!patch.findMPC(4,1));
  }

  SECTION("Ties a resolution refused are left for the next one to see")
  {
    // A resolution which does not go through has resolved nothing, and the
    // ties it was given are the ties the next one is given
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    MPC* up = new MPC(1,1,2.0);
    REQUIRE(patch.addMPC(up));
    REQUIRE(up);
    MPC* same = new MPC(2,1,2.0);
    REQUIRE(patch.addMPC(same));
    REQUIRE(same);
    patch.addFlippedTie(1,patch,2);
    REQUIRE(!ASMbase::resolveFlippedTies({&patch}));
    REQUIRE(!ASMbase::resolveFlippedTies({&patch}));
  }

  SECTION("A tie the equations on its two ends do not say")
  {
    // where one term of the two differs, they say two things of the
    // quantity the ties give one value
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    MPC* up = new MPC(1,1);
    REQUIRE(patch.addMPC(up));
    REQUIRE(up);
    up->addMaster(3,1,1.0);
    up->addMaster(4,1,2.0);
    MPC* down = new MPC(2,1);
    REQUIRE(patch.addMPC(down));
    REQUIRE(down);
    down->addMaster(3,1,-1.0);
    down->addMaster(4,1,-3.0);
    patch.addFlippedTie(1,patch,2);
    REQUIRE(!ASMbase::resolveFlippedTies({&patch}));
  }

  SECTION("A tie between ends whose equations differ by a term")
  {
    // and one of them may say everything the other does and more
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    MPC* up = new MPC(1,1);
    REQUIRE(patch.addMPC(up));
    REQUIRE(up);
    up->addMaster(3,1,1.0);
    up->addMaster(4,1,2.0);
    MPC* down = new MPC(2,1);
    REQUIRE(patch.addMPC(down));
    REQUIRE(down);
    down->addMaster(3,1,-1.0);
    down->addMaster(4,1,-2.0);
    down->addMaster(5,1,-1.0);
    patch.addFlippedTie(1,patch,2);
    REQUIRE(!ASMbase::resolveFlippedTies({&patch}));
  }

  SECTION("A tie between ends whose equations name different terms")
  {
    // and the two say as little of one another where they are written in
    // terms of degrees of freedom which are not the same
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    MPC* up = new MPC(1,1);
    REQUIRE(patch.addMPC(up));
    REQUIRE(up);
    up->addMaster(3,1,1.0);
    up->addMaster(4,1,2.0);
    MPC* down = new MPC(2,1);
    REQUIRE(patch.addMPC(down));
    REQUIRE(down);
    down->addMaster(3,1,-1.0);
    down->addMaster(5,1,-2.0);
    patch.addFlippedTie(1,patch,2);
    REQUIRE(!ASMbase::resolveFlippedTies({&patch}));
  }

  SECTION("A loop beside a value a function gives later")
  {
    // The constant is nothing to a loop its equation is no part of, and
    // such a loop is as redundant as any other
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    REQUIRE(patch.add2PC(1,1,2,7,1.0));
    MPC* down = new MPC(2,1);
    REQUIRE(patch.addMPC(down));
    REQUIRE(down);
    down->addMaster(3,1,1.0);
    MPC* up = new MPC(3,1);
    REQUIRE(patch.addMPC(up));
    REQUIRE(up);
    up->addMaster(2,1,1.0);

    MPCSet allMPCs;
    REQUIRE(ASMbase::mergeAndGetAllMPCs({&patch},allMPCs));

    REQUIRE(patch.findMPC(1,1));
    REQUIRE(patch.findMPC(2,1));
    REQUIRE(!patch.findMPC(3,1)); // the half of the loop which says no more
  }

  SECTION("A loop over an equation which carries a constant")
  {
    // Going the two ways round the loop leaves the constant no value but
    // zero, and following it instead takes the resolution round without end
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    MPC* given = new MPC(1,1,1.0);
    REQUIRE(patch.addMPC(given));
    REQUIRE(given);
    given->addMaster(2,1,1.0);
    MPC* back = new MPC(2,1);
    REQUIRE(patch.addMPC(back));
    REQUIRE(back);
    back->addMaster(1,1,1.0);

    MPCSet allMPCs;
    REQUIRE(!ASMbase::mergeAndGetAllMPCs({&patch},allMPCs));
  }

  SECTION("A chain through a component whose digits read as a fixed one")
  {
    // A master is dropped where the model holds it, and a component beyond
    // the fixation codes is not the one its own digits spell
    ASMbase::resetNumbering();
    ASMSquare patch(11);
    REQUIRE(patch.generateFEMTopology());
    MPC* cons = new MPC(1,1);
    REQUIRE(patch.addMPC(cons));
    REQUIRE(cons);
    cons->addMaster(3,11,1.0);
    patch.fix(3,1); // component 1 of the node the chain runs through, not 11
    patch.addFlippedTie(1,patch,2);

    MPCSet allMPCs;
    REQUIRE(ASMbase::mergeAndGetAllMPCs({&patch},allMPCs));
    ASMbase::resolveMPCchains(allMPCs,{&patch},true);

    REQUIRE(cons->getNoMaster() == 1);
    REQUIRE(cons->getMaster(0).node == 3);
    REQUIRE(cons->getMaster(0).dof == 11);
  }

  SECTION("A tie onto a value a projection gives later")
  {
    // A condition the projection fills in carries a placeholder until it
    // does, and holds its node at no value this resolution knows
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    REQUIRE(patch.prescribe(1,1,-7) == 0);
    const MPC* given = patch.findMPC(1,1);
    REQUIRE(given);
    REQUIRE(given->getNoMaster() == 0);
    REQUIRE(given->getSlave().coeff == 1.0);

    MPC* down = new MPC(2,1,-1.0);
    REQUIRE(patch.addMPC(down));
    REQUIRE(down);
    patch.addFlippedTie(1,patch,2);
    REQUIRE(!ASMbase::resolveFlippedTies({&patch}));
  }

  SECTION("A tie onto a node merged away through another patch")
  {
    // The nodes are numbered again as the model is connected, and one of
    // them may be merged through a patch which knows of no tie on it
    ASMbase::resetNumbering();
    ASMSquare tied(1), third(1), far(1);
    REQUIRE(tied.generateFEMTopology());
    REQUIRE(third.generateFEMTopology());
    REQUIRE(far.generateFEMTopology());
    REQUIRE(tied.getNodeID(1) == 1);
    REQUIRE(third.getNodeID(1) == 5);
    REQUIRE(far.getNodeID(1) == 9);

    tied.addFlippedTie(1,far,1);
    REQUIRE(far.mergeNodes(1,third.getNodeID(1),false));
    REQUIRE(far.getNodeID(1) == 5); // and node 9 is no node of the model

    REQUIRE(ASMbase::resolveFlippedTies({&tied,&third,&far}));
    const MPC* tie = third.findMPC(5,1);
    REQUIRE(tie);
    REQUIRE(tie->getNoMaster() == 1);
    REQUIRE(tie->getMaster(0).node == 1);
    REQUIRE(tie->getMaster(0).coeff == -1.0);
  }
}


TEST_CASE("TestASMs2D.ProjectedDirichlet")
{
  // A condition the projection fills in is given a negative code, and the
  // projection evaluates the function the positive one names. It therefore
  // varies in time with that function, as a condition evaluated here does.
  VaryingFunc varying;
  const std::map<int,RealFunc*> func = {{7,&varying}};
  const std::map<int,VecFunc*> vfunc;

  SECTION("A condition of the patch varies with its function")
  {
    ASMbase::resetNumbering();
    ASMSquare patch(1);
    REQUIRE(patch.generateFEMTopology());
    REQUIRE(patch.prescribe(1,1,-7) == 0);
    REQUIRE(patch.hasTimeDependentDirichlet(func,vfunc));
  }

  // The sign of the code says who evaluates the condition, and a rotation
  // reads the function it names whichever of the two that is
  SECTION("A rotation of a C1 patch reads the function it names")
  {
    ASMbase::resetNumbering();
    ASMSquareBase<ASMs2DC1> patch(1);
    REQUIRE(patch.generateFEMTopology());
    REQUIRE(patch.add2PC(1,1,2,-7,1.0));
    REQUIRE(patch.updateDirichlet(func,vfunc,0.0,nullptr,false));
  }
}
