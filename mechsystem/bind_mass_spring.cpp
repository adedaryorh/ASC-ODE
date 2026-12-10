#include <sstream>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/stl_bind.h>

#include "mass_spring.hpp"
#include "Newmark.hpp"

namespace py = pybind11;

PYBIND11_MAKE_OPAQUE(std::vector<Mass<3>>);
PYBIND11_MAKE_OPAQUE(std::vector<Fix<3>>);
PYBIND11_MAKE_OPAQUE(std::vector<Spring>);
PYBIND11_MAKE_OPAQUE(std::vector<DistanceConstraint>);

PYBIND11_MODULE(mass_spring, m) {
    m.doc() = "mass-spring-system simulator"; 

    py::class_<Mass<2>> (m, "Mass2d")
          .def_property("mass",
                    [](Mass<2> & m) { return m.mass; },
                    [](Mass<2> & m, double mass) { m.mass = mass; })
      .def_property_readonly("pos",
                             [](Mass<2> & m) { return m.pos.data(); });

      ;
      
    m.def("Mass", [](double m, std::array<double,2> p)
    {
      return Mass<2>{m, { p[0], p[1] }};
    });

    
    py::class_<Mass<3>> (m, "Mass3d")
      .def_property("mass",
                    [](Mass<3> & m) { return m.mass; },
                    [](Mass<3> & m, double mass) { m.mass = mass; })
      .def_property_readonly("pos",
                             [](Mass<3> & m) { return m.pos.data(); })
      // velocity: readable and writable from Python (needed to give a start velocity)
      .def_property("vel",
                    [](Mass<3> & m) { return m.vel.data(); },
                    [](Mass<3> & m, std::array<double,3> v) { m.vel = Vec<3>{v[0], v[1], v[2]}; });
    ;

    m.def("Mass", [](double m, std::array<double,3> p)
    {
      return Mass<3>{m, { p[0], p[1], p[2] }};
    });



    py::class_<Fix<2>> (m, "Fix2d")
      .def_property_readonly("pos",
                             [](Fix<2> & f) { return f.pos.data(); });

    m.def("Fix", [](std::array<double,2> p)
    {
      return Fix<2>{ { p[0], p[1] } };
    });


    
    py::class_<Fix<3>> (m, "Fix3d")
      .def_property_readonly("pos",
                             [](Fix<3> & f) { return f.pos.data(); });
    
    m.def("Fix", [](std::array<double,3> p)
    {
      return Fix<3>{ { p[0], p[1], p[2] } };
    });

    py::class_<Connector> (m, "Connector");

    py::class_<Spring> (m, "Spring")
      .def(py::init<double, double, std::array<Connector,2>>())
      .def_property_readonly("connectors",
                             [](Spring & s) { return s.connectors; })
      ;

    
    // fixes the distance of two points (masses or fixed points); enforced with a Lagrange parameter
    py::class_<DistanceConstraint> (m, "DistanceConstraint")
      .def(py::init<double, std::array<Connector,2>>())
      .def_property_readonly("length", [](DistanceConstraint & c) { return c.length; })
      .def_property_readonly("connectors", [](DistanceConstraint & c) { return c.connectors; })
      ;

    py::bind_vector<std::vector<Mass<3>>>(m, "Masses3d");
    py::bind_vector<std::vector<Fix<3>>>(m, "Fixes3d");
    py::bind_vector<std::vector<Spring>>(m, "Springs");
    py::bind_vector<std::vector<DistanceConstraint>>(m, "DistanceConstraints");
    
    
    py::class_<MassSpringSystem<2>> (m, "MassSpringSystem2d")
      .def(py::init<>())
      .def("add", [](MassSpringSystem<2> & mss, Mass<2> m) { return mss.addMass(m); })
      ;
      
        
    py::class_<MassSpringSystem<3>> (m, "MassSpringSystem3d")
      .def(py::init<>())
      .def("__str__", [](MassSpringSystem<3> & mss) {
        std::stringstream sstr;
        sstr << mss;
        return sstr.str();
      })
      .def_property("gravity", [](MassSpringSystem<3> & mss) { return mss.getGravity().data(); },
                    [](MassSpringSystem<3> & mss, std::array<double,3> g) { mss.setGravity(Vec<3>{g[0],g[1],g[2]}); })
      // gravitational constant G for the attraction between the masses (0 = off)
      .def_property("newton_g", [](MassSpringSystem<3> & mss) { return mss.getNewtonG(); },
                    [](MassSpringSystem<3> & mss, double G) { mss.setNewtonG(G); })
      .def("add", [](MassSpringSystem<3> & mss, Mass<3> m) { return mss.addMass(m); })
      .def("add", [](MassSpringSystem<3> & mss, Fix<3> f) { return mss.addFix(f); })
      .def("add", [](MassSpringSystem<3> & mss, Spring s) { return mss.addSpring(s); })
      .def("add", [](MassSpringSystem<3> & mss, DistanceConstraint c) { return mss.addConstraint(c); })
      .def_property_readonly("constraints", [](MassSpringSystem<3> & mss) -> auto& { return mss.constraints(); })
      // the Lagrange parameters of the distance constraints (the forces along the constraints)
      .def_property_readonly("lambdas", [](MassSpringSystem<3> & mss) { return mss.lambdas(); })
      .def_property_readonly("masses", [](MassSpringSystem<3> & mss) -> auto& { return mss.masses(); })
      .def_property_readonly("fixes", [](MassSpringSystem<3> & mss) -> auto& { return mss.fixes(); })
      .def_property_readonly("springs", [](MassSpringSystem<3> & mss) -> auto& { return mss.springs(); })
      .def("__getitem__", [](MassSpringSystem<3> & mss, Connector & c) {
        if (c.type==Connector::FIX) return py::cast(mss.fixes()[c.nr]);
        else return py::cast(mss.masses()[c.nr]);
      })
      
      .def("getState", [] (MassSpringSystem<3> & mss) {
        Vector<> x(mss.stateDim());
        Vector<> dx(mss.stateDim());
        Vector<> ddx(mss.stateDim());
        mss.getState (x, dx, ddx);
        return std::vector<double>(x.range(0, 3*mss.masses().size()));
      })

      // velocities of all masses, same layout as getState (x1,y1,z1,x2,y2,z2,...)
      .def("getVelocities", [] (MassSpringSystem<3> & mss) {
        Vector<> x(mss.stateDim());
        Vector<> dx(mss.stateDim());
        Vector<> ddx(mss.stateDim());
        mss.getState (x, dx, ddx);
        return std::vector<double>(dx.range(0, 3*mss.masses().size()));
      })

      // set the stored accelerations to the true ones a = M^{-1} F(x) at the current positions.
      // The time stepper starts from the stored acceleration, so call this once after the start state is set.
      // With distance constraints this also computes the consistent start values of the Lagrange parameters
      // (the velocities must fit the constraints).
      .def("update_acceleration", [](MassSpringSystem<3> & mss) {
        if (mss.constraints().size() > 0)
          {
            makeConsistent (mss);
            return;
          }
        Vector<> x(3*mss.masses().size());
        Vector<> dx(3*mss.masses().size());
        Vector<> ddx(3*mss.masses().size());
        mss.getState (x, dx, ddx);
        MSS_Function<3> f(mss);
        f.evaluate (x, ddx);
        mss.setState (x, dx, ddx);
      })

      // rho_inf in [0,1]: 1 = no numerical damping (energy is kept), smaller = more damping. Default as before: 0.8
      .def("simulate", [](MassSpringSystem<3> & mss, double tend, size_t steps, double rho_inf) {
        Vector<> x(mss.stateDim());
        Vector<> dx(mss.stateDim());
        Vector<> ddx(mss.stateDim());
        mss.getState (x, dx, ddx);

        auto mss_func = std::make_shared<MSS_Function<3>> (mss);
        // the mass function does not act on the Lagrange parameters: Projector (identity without constraints)
        std::shared_ptr<NonlinearFunction> mass = std::make_shared<Projector> (x.size(), 0, 3*mss.masses().size());

        SolveODE_Alpha(tend, steps, rho_inf, x, dx, ddx, mss_func, mass);

        mss.setState (x, dx, ddx);  
    }, py::arg("tend"), py::arg("steps"), py::arg("rho_inf") = 0.8);


  
    
}
