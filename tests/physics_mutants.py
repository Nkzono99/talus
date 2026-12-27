"""One-site physics mutations, ported to the current tree; no verification code is mutated.

M01..M24 retain the original exp/defects meanings (M20/M23 are positive controls).
N* exercise the finished A1/A2/B/F1/F2/F3/F4/F4b/F5 changes. Exact replacement
counts are validated before the campaign; a patch/build failure is never a kill.
"""
MUTANTS = {}


def one(mid, description, file, old, new, suite="physics", control=False):
    assert mid not in MUTANTS, mid
    MUTANTS[mid] = dict(description=description, edits=[(file, old, new)], suite=suite, control=control)


one("M01", "surface deposition sign", "src/particles.cpp", "with_surface[c][i] += f[i];", "with_surface[c][i] -= f[i];", "verify")
one("M02", "dielectric permittivity omitted", "src/field.cpp", "= epsilon(c) * c.volume * dot(c.grad[i], c.grad[j]);", "= c.volume * dot(c.grad[i], c.grad[j]);", "verify")
one("M03", "surface charge goes to one node", "src/sources.cpp", "weights[i] = i == face ? 0 : std::max(0., weights[i]);", "weights[i] = i == (face == 0 ? 1 : 0) ? 1 : 0;", "verify")
one("M04", "hit velocity correction omitted", "src/particles.cpp", "charge_mass(p), p.end_kick - p.remaining)", "charge_mass(p), 0.)")
one("M05", "reflected half kick omitted", "src/particles.cpp", "p.v = boris_velocity(p.v, p.segment_electric, physics.magnetic, charge_mass(p),\n                             p.end_kick);\n        if (dot(p.v, normal)", "/* omitted reflection half kick */\n        if (dot(p.v, normal)")
one("M06", "SEE yield doubled", "src/models.cpp", "return yield_max * x * std::exp(1 - x);", "return 2 * yield_max * x * std::exp(1 - x);")
one("M07", "photo cosine sign reversed", "src/sources.cpp", ": std::max(0., dot(c.outward(face), incident));", ": std::max(0., -dot(c.outward(face), incident));")
one("M08", "inflow flux doubled", "src/sources.cpp", "stochastic_count(scale * flux", "stochastic_count(2 * scale * flux")
one("M09", "birth full kick instead of half", "src/sources.cpp", "charge_mass, p.end_kick);", "charge_mass, remaining);")
one("M10", "finish kick omits the field", "src/sources.cpp", "v = boris_velocity(v, field.electric.at(particles.cell(i)), physics.magnetic", "v = boris_velocity(v, {}, physics.magnetic", "verify")
one("M11", "uniform rather than Lambert cosine", "src/models.cpp", "const double mu = std::sqrt(rng.uniform()), angle", "const double mu = rng.uniform(), angle")
one("M12", "diffuse and backscatter swapped", "src/particles.cpp", "velocity = norm(hit_velocity) * cosine_direction(-1. * normal, rng);\n      else\n        velocity = -1. * hit_velocity;", "velocity = -1. * hit_velocity;\n      else\n        velocity = norm(hit_velocity) * cosine_direction(-1. * normal, rng);")
one("M13", "constant SEE yield", "src/models.cpp", "return yield_max * x * std::exp(1 - x);", "return yield_max + 0 * x;")
one("M14", "SEE threshold not subtracted", "src/models.cpp", "const double x = (energy - yield_threshold) / yield_peak_energy;", "const double x = energy / yield_peak_energy;")
one("M15", "hit time correction sign reversed", "src/particles.cpp", "charge_mass(p), p.end_kick - p.remaining)", "charge_mass(p), p.remaining - p.end_kick)")
one("M16", "inflow flux ten percent too large", "src/sources.cpp", "stochastic_count(scale * flux", "stochastic_count(1.1 * scale * flux")
one("M17", "particle charge deposited without shape weights", "src/particles.cpp", "sum[k] += q * w[k];", "sum[k] += q * .25;", "verify")
one("M18", "all inflow births at start of step", "src/sources.cpp", "births[i].push_back({x, v, dt * rng.uniform(), static_cast<int>(si), injected_event});", "births[i].push_back({x, v, dt + 0 * rng.uniform(), static_cast<int>(si), injected_event});")
one("M19", "photo and thermal temperatures swapped", "src/sources.cpp", "temperature{law.photo_temperature, law.thermal_temperature};", "temperature{law.thermal_temperature, law.photo_temperature};")
one("M20", "CONTROL: electric field sign reversed", "src/field.cpp", "electric[c] = electric[c] - potential[cell.node[i]] * cell.grad[i];", "electric[c] = electric[c] + potential[cell.node[i]] * cell.grad[i];", "verify", True)
one("M21", "nonuniform face position sampling", "src/sources.cpp", "const double a = std::sqrt(rng.uniform()), b", "const double a = rng.uniform(), b")
one("M22", "impact energy ignores mass", "src/particles.cpp", "const double hit_energy = .5 * mass(p) * dot(hit_velocity, hit_velocity);", "const double hit_energy = .5 * dot(hit_velocity, hit_velocity);")
one("M23", "CONTROL: Boris rotation sign reversed", "include/talus/models.hpp", "const auto t = (.5 * qm * dt) * b, s", "const auto t = (-.5 * qm * dt) * b, s", "extensions", True)
one("M24", "old end_kick after reflection", "src/particles.cpp", "p.v = velocity;\n      if (field) {\n        p.segment_electric = field->electric.at(p.cell);\n        p.end_kick = .5 * p.remaining;", "p.v = velocity;\n      if (field) {\n        p.segment_electric = field->electric.at(p.cell);\n        /* end_kick not updated */")
one("N01", "A1 hop return time halved", "src/particles.cpp", "acceleration > 0 ? 2 * u / acceleration : 0", "acceleration > 0 ? u / acceleration : 0", "defects")
one("N02", "A1 unspent time after hop discarded", "src/particles.cpp", "wall.hop_tail = p.remaining - tau;", "wall.hop_tail = 0;", "defects")
one("N03", "A1 sliding heat sign reversed", "src/particles.cpp", "sliding_heat += .5 * mass(p) * p.weight * vn * vn;", "sliding_heat -= .5 * mass(p) * p.weight * vn * vn;", "defects")
one("N04", "A1 tangent slide velocity erased", "src/particles.cpp", "p.v = p.v - vn * normal;", "p.v = {};", "defects")
one("N05", "A2 cumulative event count omitted", "src/surface.cpp", "++ledger.count[event];", "/* omitted lifetime count */")
one("N06", "A2 signed event charge reversed", "src/surface.cpp", "ledger.charge[event] += q;", "ledger.charge[event] -= q;")
one("N07", "A2 consistent flux omits volume RHS", "src/surface.cpp", "a[i] = -c.volume * dot(c.grad[i], field.electric[ci]) -\n               field.plasma_load.at(ci)[i] - background_density * c.volume / 4;", "a[i] = -c.volume * dot(c.grad[i], field.electric[ci]) - background_density * c.volume / 4;", "extensions")
one("N08", "A2 face charge density doubled", "src/surface.cpp", "result.sigma[i] / result.area[i] : 0;", "2 * result.sigma[i] / result.area[i] : 0;", "extensions")
one("N09", "A2 equal loading uses constant ppc counts", "src/sources.cpp", "physics.equal_weight ? s.density * c.volume / s.macro_weight : s.ppc", "physics.equal_weight ? s.ppc : s.ppc", "extensions")
one("N10", "A2 equal loading retains volume weights", "src/sources.cpp", "? s.macro_weight : s.density * c.volume / s.ppc));", "? s.density * c.volume / s.ppc : s.density * c.volume / s.ppc));", "extensions")
one("N11", "F1 shadow rays point away from source", "src/shadow.cpp", "shadow_triangle(c, face), -1. * incident, &value", "shadow_triangle(c, face), incident, &value", "shadowing")
one("N12", "F1 geometric lit fraction ignored in births", "src/sources.cpp", "law.photo_flux * light * lit, law.thermal_flux", "law.photo_flux * light + 0 * lit, law.thermal_flux", "shadowing")
one("N13", "F2 collected body charge sign reversed", "src/sources.cpp", "body->second += charge;", "body->second -= charge;", "floating")
one("N14", "F2 reduced row body charge sign reversed", "src/field.cpp", "values[body.second - first] += floating_charge.at(body.first);", "values[body.second - first] -= floating_charge.at(body.first);", "floating")
one("N15", "F2 reduced RHS loses plasma and sheet load", "src/field.cpp", "PS_PETSC(MatMultTranspose(prolongation, load, rhs));", "PS_PETSC(VecSet(rhs, 0.));", "floating")
one("N16", "F5 reservoir flux scale applied one step late", "src/sources.cpp", "  update_reservoirs(dt);", "  /* delayed feedback */")
MUTANTS["N16"]["edits"].append(("src/sources.cpp", "  drift(dt, &field, loaded, moments);", "  drift(dt, &field, loaded, moments);\n  update_reservoirs(dt);"))
one("N17", "F5 inflow species temperatures swapped", "src/sources.cpp", "for (const auto &s : physics.species) inflow.push_back(s.inflow());", "for (const auto &s : physics.species) inflow.push_back(s.inflow());\n  if (inflow.size() > 1) std::swap(inflow[0].temperature, inflow[1].temperature);")
one("N18", "F4 split changes momentum and energy", "src/weights.cpp", "create_particle(ci, si, parent.x, parent.v, parent.weight / number)", "create_particle(ci, si, parent.x, 1.01 * parent.v, parent.weight / number)", "weights")
one("N19", "F4 merge mean ignores weights", "src/weights.cpp", "v[d] += static_cast<long double>(p.weight) * p.v[d];", "v[d] += p.v[d];", "weights")
one("N20", "F4 merge exchanges diagonal second moments", "src/weights.cpp", "std::sqrt(static_cast<double>(variance[d] / total))", "std::sqrt(static_cast<double>(variance[(d + 1) % 3] / total))", "weights")
one("N21", "F4 merge removes velocity variance", "src/weights.cpp", "std::sqrt(static_cast<double>(variance[d] / total))", "0 * std::sqrt(static_cast<double>(variance[d] / total))", "weights")
one("N22", "F4 warm start enabled for preonly", "src/field.cpp", "const bool uses_guess = std::string(type) != KSPPREONLY;", "const bool uses_guess = true;")
one("N23", "F4 explicit cold start ignored", "src/field.cpp", "if (!set && production_default)", "if (production_default)")
one("N24", "B SEE parent order depends on resident ordering", "src/particles.cpp", "return a.particle.id < b.particle.id;", "return false;", "hybrid")
one("N25", "F4 split loses remaining kick", "src/weights.cpp", "child.end_kick = parent.end_kick;", "child.end_kick = 0;", "weights")
one("N26", "F4 restart starts averaging in the past", "src/surface.cpp", "window_start = std::max(time, std::max(0., next.average_start));", "window_start = std::max(0., next.average_start);", "extensions")
one("N27", "F4 restart discards lifetime events", "src/surface.cpp", "options = next;", "for (auto &t : total) t.count = {};\n  options = next;", "extensions")
one("N28", "F3 terrain plasma/solid materials interchanged", "talus/meshing/terrain_mesh.py", "materials = np.tile(mat.ravel()[keep], 6)", "materials = 3 - np.tile(mat.ravel()[keep], 6)", "terrain")
one("N29", "F3 dielectric interface tagged as absorbing wall", "talus/meshing/terrain_mesh.py", "quad(axis, plane, interface, 30)", "quad(axis, plane, interface, 20)", "terrain")
one("E01", "EMA linear instead of exponential alpha", "src/averages.cpp", "return -std::expm1(-interval / tau);", "return interval / tau;", "averages")
one("E02", "EMA missing decay of past samples", "src/averages.cpp", "sum = (1 - a) * sum + a * input;", "sum = sum + a * input;", "averages")
one("E03", "EMA bias correction omitted", "include/talus/averages.hpp", "weight > 0 ? sum / weight : 0", "weight > 0 ? sum : 0", "averages")
one("E04", "EMA ignores update interval in alpha", "src/averages.cpp", "alpha(options.every * dt, options.tau)", "alpha(dt, options.tau)", "averages")
one("E05", "EMA density loses macro weight", "include/talus/particles.hpp", "m[0] += weight;", "m[0] += 1;", "averages")
one("E06", "EMA velocity loses macro weight", "include/talus/particles.hpp", "m[1 + d] += weight * v[d];", "m[1 + d] += v[d];", "averages")
one("E07", "EMA second moment loses macro weight", "include/talus/particles.hpp", "m[4 + d] += weight * v[d] * v[d];", "m[4 + d] += v[d] * v[d];", "averages")
one("E08", "EMA temperature fails to subtract mean squared", "src/averages.cpp", "m[4 + d] / m[0] - u * u", "m[4 + d] / m[0] + 0 * u", "averages")
one("E09", "EMA temperature omits mass", "src/averages.cpp", "mass * std::max(0.,", "1 * std::max(0.,", "averages")
one("E10", "EMA current uses one step duration", "src/averages.cpp", "pending_time * field.mesh.cells[ci].area(face)", "dt * field.mesh.cells[ci].area(face)", "averages")
one("E11", "EMA current omits face area", "src/averages.cpp", "pending_time * field.mesh.cells[ci].area(face)", "pending_time", "averages")
one("E12", "EMA current loses charge on skipped steps", "src/averages.cpp", "pending_time += dt;", "pending_time += dt;\n  if (!due(step, time)) for (std::size_t i = 0; i < faces.size(); ++i) if (i % face_width() >= 2 + 2 * ns) faces[i] = 0;", "averages")
one("E13", "EMA density omits cell volume", "src/averages.cpp", "deposition[ci * 7 * ns + j] / field.mesh.cells[ci].volume", "deposition[ci * 7 * ns + j]", "averages")
one("E14", "EMA sigma sign reversed", "src/averages.cpp", "accumulate(row[0], face_sigma", "accumulate(row[0], -face_sigma", "averages")
one("E15", "EMA flux uses raw cell field", "src/averages.cpp", "face_fields(field, values, ci, face)[2]", "face_fields(field, values, ci, face)[1]", "averages")
one("E16", "EMA bias weight held at one", "src/averages.cpp", "accumulate(weight, 1, a);", "weight = 1;", "averages")
one("E17", "EMA mean velocity omits number normalization", "src/averages.cpp", "m[1 + d] / m[0] : 0", "m[1 + d] : 0", "averages")
one("N30", "P1 flux sampler mixture weight without sqrt(2 pi)", "src/models.cpp",
    "const double rayleigh_probability = 1 / (1 + std::sqrt(2 * pi) * (mean / sigma));",
    "const double rayleigh_probability = 1 / (1 + (mean / sigma));")
one("N31", "P1 flux sampler accepts the whole Gaussian below the drift", "src/models.cpp",
    "if (x > 0 && (x >= mean || rng.uniform() < x / mean)) return x;",
    "if (x > 0) return x;")
one("N32", "P1 affine walk endpoint uses half the remaining time", "src/particles.cpp",
    "b[i] = a[i] + p.remaining * b[i];",
    "b[i] = a[i] + .5 * p.remaining * b[i];", "verify")
one("P201", "P2 reverse scatter drops ghost contributions", "src/field.cpp",
    "  // The gather graph includes ghost nodes and maps geometric (not reduced",
    "  PetscInt first, last;\n  VecGetOwnershipRange(load, &first, &last);\n"
    "  PetscScalar *a; VecGetArray(local_load, &a);\n"
    "  for (std::size_t n = 0; n < mesh.nodes.size(); ++n)\n"
    "    if (mesh.nodes[n].gid < first || mesh.nodes[n].gid >= last) a[n] = 0;\n"
    "  VecRestoreArray(local_load, &a);\n"
    "  // The gather graph includes ghost nodes and maps geometric (not reduced", "hybrid")
one("P202", "P2 reverse scatter overwrites shared contributions", "src/field.cpp",
    "VecScatterBegin(scatter, local_load, nodal, ADD_VALUES, SCATTER_REVERSE)",
    "VecScatterBegin(scatter, local_load, nodal, INSERT_VALUES, SCATTER_REVERSE)", "hybrid")
MUTANTS["P202"]["edits"].append(("src/field.cpp",
    "VecScatterEnd(scatter, local_load, nodal, ADD_VALUES, SCATTER_REVERSE)",
    "VecScatterEnd(scatter, local_load, nodal, INSERT_VALUES, SCATTER_REVERSE)"))
one("P203", "P2 stable index duplicates the block's first particle", "src/particles.cpp",
    "indices[next[ParticleStore::cell_of(tag[i])]++] = static_cast<std::uint32_t>(i);",
    "indices[next[ParticleStore::cell_of(tag[i])]++] = static_cast<std::uint32_t>(begin);", "hybrid")
one("P204", "P2 fused kinetic diagnostic loses the final velocity", "src/sources.cpp",
    "sums[block][1] += .5 * s.mass * particles.weight[i] * dot(v, v);",
    "sums[block][1] += .5 * s.mass * particles.weight[i];", "verify")
one("P205", "P2 fused charge diagnostic ignores macro weight", "src/sources.cpp",
    "sums[block][0] += particles.weight[i] * s.charge;", "sums[block][0] += s.charge;", "verify")
one("P206", "P2 first-walk kick omitted for resident particles", "src/particle_kernels.cpp",
    "if (push.electric) v = boris_velocity(", "if (false) v = boris_velocity(", "verify")
one("P207", "P2 source finalization discards the birth flight time", "src/sources.cpp",
    "prepare_birth(p, &field, physics.magnetic, charge_mass(p), birth.remaining);",
    "prepare_birth(p, &field, physics.magnetic, charge_mass(p), 0.);", "physics")
one("P208", "P2 parallel migration bucket copies the wrong particle", "src/particles.cpp",
    "chunk.migrants.emplace_back(p, face - 4);",
    "chunk.migrants.emplace_back(chunk.migrants.empty() ? p : chunk.migrants[0].first, face - 4);", "hybrid")
one("P209", "P2 source finalization reverses external charge", "src/sources.cpp",
    "external_charge += birth.charge;", "external_charge -= birth.charge;", "hybrid")
one("P210", "P2 source finalization reverses floating emission charge", "src/sources.cpp",
    "floating_charge.at(tag) += stored;", "floating_charge.at(tag) -= stored;", "physics")
one("P211", "charge ledger drops the compensated low part", "include/talus/numeric.hpp",
    "return total + lost;", "return total;", "verify")

one("I101", "case physical time factor doubled", "src/case.cpp", '{"time",time}', '{"time",2*time}', "case")
one("I102", "case file overrides the command line", "src/case.cpp", 'final[k]=v;origins[k]="command line";', 'if(!final.count(k))final[k]=v;origins[k]="command line";', "case")
one("I103", "unknown TOML key ignored", "src/case.cpp", 'require(spec,"Unknown case key: "+key);', 'if(!spec)continue;', "case")
one("I104", "top surface maps to bottom tag", "src/case_mesh.cpp", 'boundary=="open"?50:11', 'boundary=="open"?50:10', "case")
one("I105", "amu mass factor off by 10", "src/case.cpp", 'return me/1.66053906660e-27;', 'return me/1.66053906660e-26;', "case")
one("I106", "solver.petsc passthrough dropped", "src/case.cpp", 'set_option(c,"-"+name,petsc_value(*node,spec,1,key),key);continue;', 'continue;', "case")
one("I201", "builtin snapping disabled", "src/case_builtin.cpp", 'alpha_long=.21509, alpha_short=.35900', 'alpha_long=0, alpha_short=0', "builtin")
one("I202", "builtin interface tag dropped", "src/case_builtin.cpp", 'raw.faces[f]=tag(a==0?b:b==0?a:material(a)==0?a:b);', 'raw.faces[f]=20;', "builtin")
one("I203", "builtin sphere inside test reversed", "src/case_builtin.cpp", 'return norm(q)-1;', 'return 1-norm(q);', "builtin")
one("Z21", "builtin rotation sense flipped", "src/case_builtin.cpp", 'axis[u]=c*x-s*axis[v];axis[v]=s*x+c*axis[v];', 'axis[u]=c*x+s*axis[v];axis[v]=-s*x+c*axis[v];', "builtin")
one("Z22", "builtin rotation order reversed", "src/case_builtin.cpp", 'for(int j=0;j<3;++j){const double c=std::cos(angles[j]*pi/180)', 'for(int j=2;j>=0;--j){const double c=std::cos(angles[j]*pi/180)', "builtin")
one("Z23", "builtin part scale ignored", "src/case_builtin.cpp", 'b.r[a]*=scale[a];', ';', "builtin")
one("Z24", "builtin conductor tags not numbered", "src/case_builtin.cpp", 'const int tag=model=="conductor"?conductor++:', 'const int tag=model=="conductor"?conductor:', "builtin")
one("Z25", "builtin locked plane vertices snap off-plane", "src/case_builtin.cpp", 'if(!allowed)continue;', 'if(!allowed){}', "builtin")

one("I2B01", "builtin local refinement uses bulk size", "src/case_builtin.cpp", '})>1.45*h*(1+1e-12)', '})>1.45*bulk*(1+1e-12)', "builtin")
one("I2B02", "builtin coarse-fine face subdivision disabled", "src/case_builtin.cpp", 'const int parts=neighbor.width&&neighbor.width<b.width?2:1,w=b.width/parts;', 'const int parts=1,w=b.width/parts;', "builtin")
one("I2B03", "builtin feature plane constraints disabled", "src/case_builtin.cpp", 'if(b.aligned_box||b.cylinder_axis==a){planes.push_back', 'if(false){planes.push_back', "builtin")
one("Z27", "builtin periodic face refinement not paired", "src/case_builtin.cpp", 'for(int a=0;a<3;++a)if(periodic[a]&&(key[a]==0||key[a]+width==extent[a])) {', 'for(int a=0;a<3;++a)if(false&&periodic[a]&&(key[a]==0||key[a]+width==extent[a])) {', "builtin")
one("Z28", "builtin BCC cut stencil disabled", "src/case_builtin.cpp", 'const bool bcc=!line_contact&&std::any_of', 'const bool bcc=false&&std::any_of', "builtin")
one("I2C01", "builtin implicit growth cap restored", "src/case_builtin.cpp", 'growth=number(m,"growth",std::numeric_limits<double>::infinity())', 'growth=number(m,"growth",1.1)', "builtin")
one("I2C02", "builtin root isotropy disabled", "src/case_builtin.cpp", 'curved_contact?std::ceil(length/(1.45*bulk)):std::round(length/root_size)', 'std::ceil(length/(1.45*bulk))', "builtin")
one("I2C03", "builtin quality smoothing disabled", "src/case_builtin.cpp", 'pass<8;', 'pass<0;', "builtin")
one("I2C04", "builtin automatic support check bypassed", "src/case.cpp", 'case_builtin_auto_scope(c.data->scene);', '', "builtin")
one("I2C05", "builtin artificial plane extensions locked", "src/case_builtin.cpp", 'fixed[a]=fixed[a]||near;', 'fixed[a]=true;', "builtin")
one("I2C06", "builtin ground contact roundoff not merged", "src/case_builtin.cpp", 'if(ground&&a==2)for(auto &x:planes)if(std::abs(x)<tolerance)x=0;', '', "builtin")
one("Z29", "builtin smoothing moves interface points", "src/case_builtin.cpp", 'if(a<0||(reference_points[v][a]>=b.lower[a]&&reference_points[v][a]<=b.upper[a]))continue;', 'if(a<0||(reference_points[v][a]>=b.lower[a]&&reference_points[v][a]<=b.upper[a])){}', "builtin")
one("Z30", "builtin smoothing ignores fixed planes", "src/case_builtin.cpp", 'for(int a=0;a<3;++a)if(fixed[a])p[a]=start[a];raw.points[v]=p;', 'raw.points[v]=p;', "builtin")
one("Z31", "builtin smoothing accepts non-improving moves", "src/case_builtin.cpp", 'if(score>best+1e-10){best=score;selected=p;changed=true;}', 'if(score>0){best=score;selected=p;changed=true;}', "builtin")
one("P01", "contact of two dielectrics treated as a plasma surface", "include/talus/mesh.hpp", "return (a == 1) != (b == 1);", "return a != b;", "verify")
one("P02", "own permittivity of a volume tag replaced by the common one", "src/field.cpp", "permittivity.insert(permittivity.end(), options.material_epsilon.begin(), options.material_epsilon.end());", "permittivity.resize(3 + options.material_epsilon.size(), eps);", "verify")
one("P03", "builtin contact of two dielectrics tagged as a surface", "src/case_builtin.cpp", "phase(material(a))!=phase(material(b))", "material(a)!=material(b)", "builtin")
one("P04", "charging factor ignored where a particle meets the surface", "src/sources.cpp", "const double charge = physics.surface_charging_factor * carried;", "const double charge = carried;")
one("P05", "charging factor ignored for births on a floating body", "src/sources.cpp", "const double stored = physics.surface_charging_factor * -birth.charge;", "const double stored = -birth.charge;", "floating")
one("T02", "side walls block sunlight only within round-off", "src/shadow.cpp", "end + tolerance_ / std::abs(d[exit])", "end", "shadowing")
one("T01", "averaging windows close without allowing for rounded times", "src/surface.cpp", "const double round_off = 32 * std::numeric_limits<double>::epsilon() * end;", "const double round_off = 0;", "extensions")
one("W01", "contact while still leaving the wall treated as an impact", "src/particles.cpp", "if (dot(hit_velocity, normal) < 0 &&", "if (false && dot(hit_velocity, normal) < 0 &&", "defects")
one("W03", "secondaries born while the particle still leaves the wall", "src/particles.cpp", "law.backscatter + law.yield_max > 0))) {", "law.backscatter > 0))) {", "defects")
one("W02", "reflection into the other wall of an edge repeated", "src/particles.cpp", "if (wall.zero_elapsed_hits >= 8 && dot(velocity, previous_normal) > 0)", "if (false)", "defects")
# The vector kernels run by default where the CPU has AVX-512; elsewhere these survive.
one("V01", "vector walk overshoots a crossed face", "src/particle_kernels.cpp", "const __m512d part = _mm512_mul_pd(_mm512_min_pd(fraction, one), f.remaining);", "const __m512d part = f.remaining;", "verify")
one("V02", "vector deposition without shape weights", "src/particle_kernels.cpp", "table.data()));\n    for (int i = 0; i < 4; ++i) w[i] = _mm512_mul_pd(q, w[i]);", "table.data()));\n    for (int i = 0; i < 4; ++i) w[i] = _mm512_mul_pd(q, _mm512_set1_pd(.25));", "verify")
one("V03", "vector kicks omit the field", "src/particle_kernels.cpp", "v[d] = _mm512_add_pd(v[d], _mm512_mul_pd(k.factor, electric[d]));", ";", "verify")
one("V04", "vector deposition accepts an unknown species", "src/particle_kernels.cpp", 'require(within(tags.species, charge.size()), "Invalid particle species");', "", "verify")
one("V05", "vector walk links periodic faces without the shift", "src/mesh.cpp", "c.neighbor_shift[f] == V3{} && ", "", "verify")
one("V06", "vector deposition on the way without shape weights", "src/particle_kernels.cpp", "margin, _CMP_GT_OQ);\n    for (int i = 0; i < 4; ++i) w[i] = _mm512_mul_pd(q, w[i]);", "margin, _CMP_GT_OQ);\n    for (int i = 0; i < 4; ++i) w[i] = _mm512_mul_pd(q, _mm512_set1_pd(.25));", "verify")
one("V07", "closing kick on the way with that of the others", "src/particle_kernels.cpp", "tags.own_kick ? own_kicks(tags.word, push) : by_species(tags.species, push.closing, push.rotates)", "by_species(tags.species, push.closing, push.rotates)", "verify")
one("V08", "closing kick on the way omitted", "src/particle_kernels.cpp", "if (push.closes) v = boris_velocity(", "if (false) v = boris_velocity(", "verify")
one("V09", "a particle that ends beside a face stays without the walk", "src/particle_kernels.cpp", "margin, _CMP_GT_OQ);\n", "_mm512_set1_pd(-.1), _CMP_GT_OQ);\n", "verify")
one("V10", "records of lost particles not used again", "include/talus/particle_store.hpp", "{ unused_.push_back(record_of(tag)); }", "{ static_cast<void>(tag); }", "verify")
one("V11", "crossings of flights that need a closer look not counted", "src/particles.cpp", "count_crossings(push, p.cell, p.crossings - 1);", ";", "verify")
one("R01", "restored velocity off by a few units in the last place", "src/state_io.cpp", "particle.v[d] = v[3 * i + d];", "particle.v[d] = v[3 * i + d] * (1 + 1e-14);", "io")
one("R02", "restored weight off by a few units in the last place", "src/state_io.cpp", "particle.weight = weight[i];", "particle.weight = weight[i] * (1 + 1e-14);", "io")
one("L01", "conduction left out of the solve", "src/field.cpp", "options.conduction_step * conductance(c, c.grad[i], c.grad[j]);", "0 * conductance(c, c.grad[i], c.grad[j]);", "conduction")
one("L02", "sheet current follows the normal field too", "src/field.cpp", "(dot(a, b) - dot(a, n) * dot(b, n))", "dot(a, b)", "conduction")
one("L03", "sheet conductivity on every face of a dielectric cell", "src/field.cpp", "if (c.boundary[f] == 30) {", "if (true) {", "conduction")
one("L04", "charge that reached an electrode or a body stays in the dielectric", "src/field.cpp", "    values[node] = 0;\n  }\n  PS_PETSC(VecRestoreArray(moved", "  }\n  PS_PETSC(VecRestoreArray(moved", "conduction")
one("L05", "leakage into a body booked on the electrodes", "src/particles.cpp", "(tag ? floating_charge.at(tag) : electrode_charge) += charge;", "electrode_charge += charge;", "conduction")
one("L06", "surface density of the output without the conducted charge", "src/surface.cpp", "result.sigma[i] += conducted[i];", ";", "conduction")
one("L07", "conducted charge not restored", "src/state_io.cpp", 'if (field.conducted) restore("/nodes/conducted_charge", field.conducted);', "", "conduction")
one("L08", "particle charge stays on the line between a dielectric and metal", "src/field.cpp", "      left -= charge;\n      reached[at.tag] += charge;\n      values[mesh.cells[at.cell].node[at.corner]] -= charge;\n", "", "conduction")
one("S01", "barrier of the outer sheath halved", "src/outer_sheath.cpp", "options_.barrier_reflection && energy < barrier", "options_.barrier_reflection && energy < .5 * barrier", "sheath")
one("S02", "barrier compared with the total energy", "src/particles.cpp", "const double speed = dot(hit_velocity, normal);", "const double speed = norm(hit_velocity);", "sheath")
one("S03", "outer sheath inflow doubled", "src/sources.cpp", "stochastic_count(sheath->inflow_flux(static_cast<int>(si))", "stochastic_count(2 * sheath->inflow_flux(static_cast<int>(si))", "sheath")
one("S04", "returned electrons scattered", "src/particles.cpp", "      law.specular = 1;", "      law.diffuse = 1;", "sheath")
one("S05", "plane field ignores the charge next to it", "src/field.cpp", "+ plasma_load[entry / 4][i];", "+ 0 * plasma_load[entry / 4][i];", "sheath")
one("S06", "plane potential does not reach the solve", "src/field.cpp", "VecWAXPY(lift, value, plane_lift, fixed_lift)", "VecWAXPY(lift, 0., plane_lift, fixed_lift)", "sheath")
one("S07", "electron potential energy sign reversed at the plane", "src/outer_sheath.cpp", "energy + potential) / electron_.mass", "energy - potential) / electron_.mass", "sheath")
one("S08", "ion potential energy sign reversed at the plane", "src/outer_sheath.cpp", "(state_.ion_entry_potential / volt - potential)", "(state_.ion_entry_potential / volt + potential)", "sheath")
one("S09", "electron access energy ignored", "src/outer_sheath.cpp", "std::sqrt(2 * std::max(0., access) / electron_.mass), rng);", "0 * access, rng);", "sheath")
one("S10", "plane moves away from the best state", "src/outer_sheath.cpp", "potential_relaxation * (target.potential - previous)", "potential_relaxation * (previous - target.potential)", "sheath")
one("S11", "outflow spectrum not divided by the plane area", "src/outer_sheath.cpp", "value() / (area_ * window_ * dt)", "value() / (window_ * dt)", "sheath")
one("S12", "checkpoint loses the field sum of the window", "src/outer_sheath.cpp", "{field_sum_, field_mean_, field_variance_}", "{0., field_mean_, field_variance_}", "sheath")
one("S13", "returned electrons missing from the spectrum", "src/outer_sheath.cpp", "  if (charge < 0) {\n    // Every crossing", "  if (charge < 0 && energy >= barrier) {\n    // Every crossing", "sheath")
one("S14", "plane waits forever for a matching outer state", "src/outer_sheath.cpp", "if (unexplained && held_ < options_.hold_max_windows) {", "if (unexplained) {", "sheath")
one("B01", "the measured times do not weigh the cells", "src/balance.cpp", "const double rate = seconds > 0 ? seconds / estimate : 1;", "const double rate = 1;", "ranks")
one("B02", "a move that did not help is tried again and again", "src/balance.cpp", "std::min(most_patience, 2 * patience)", "patience", "ranks")
one("B03", "price of a move ignored", "src/balance.cpp", "|| lost <= patience * price)", "|| lost <= 0)", "ranks")
one("B04", "waiting for the solver counts as work", "include/talus/phases.hpp", "Phase::kick, Phase::sample, Phase::diagnostics}", "Phase::kick, Phase::sample, Phase::diagnostics, Phase::poisson}", "ranks")
one("B05", "cuts for a load that is higher than necessary", "src/balance.cpp", "    fill(high);", "    fill(mean + heaviest);", "ranks")
one("B06", "particles that arrive from other ranks leave no charge", "src/particles.cpp", "    settle();\n  }\n  deposit_rest();\n}", "    settle();\n  }\n}", "hybrid")
one("B07", "a particle that moves to another rank loses its closing kick", "src/balance.cpp", "outgoing_particles[destination].push_back(p);", "{ p.end_kick = 0; outgoing_particles[destination].push_back(p); }", "ranks")
one("B08", "all particles get the common closing kick when cells move", "src/balance.cpp", "p.cell = static_cast<int>(order - cuts[destination]);", "p.cell = static_cast<int>(order - cuts[destination]), p.end_kick = particles.particles.end_kick;", "ranks")
one("D01", "every rank reports the field energy of all ranks", "src/run_report.cpp", "sums.field_energy = field.energy_share();", "sums.field_energy = field.energy();", "ranks")
one("D02", "the shares of a surface node are not added up", "src/surface.cpp", "  field.add_shares(sum);\n", "")
one("G01", "residual norm of the solver from its own last value", "src/node_solver.cpp", "dots[2] - 2 * step * products[1]", "size * size - 2 * step * products[1]", "solver")
one("G02", "absolute limit of the solver ignored", "src/node_solver.cpp", "std::max(limits.relative * report.load, limits.absolute)", "limits.relative * report.load", "solver")
one("G03", "smoother for half of the largest eigenvalue", "src/node_solver.cpp", "center = .6 * eigenvalue, radius = .5 * eigenvalue;", "center = .3 * eigenvalue, radius = .25 * eigenvalue;", "solver")
one("G04", "no smoothing after the coarse correction", "src/node_solver.cpp", "  subtract(2);\n  smooth(3);", "", "solver")
one("G05", "directions of the solver not conjugate", "src/node_solver.cpp", "report.iterations ? -step * dots[1] / last : 0;", "0;", "solver")
one("G06", "a rank missing from the sums of the solver", "src/node_team.cpp", "for (int other = first + 1; other < end; ++other) {", "for (int other = first + 2; other < end; ++other) {", "solver")
one("G07", "coarse correction left out", "src/node_solver.cpp", "  for (int i = 0; i < n; ++i) correction[i] += change[i];\n  subtract(2);", "  std::fill(change, change + n, T(0));\n  subtract(2);", "solver")
one("G08", "single precision whatever the solver amplifies", "include/talus/node_solver.hpp", "double amplification = 1e8;", "double amplification = 1e300;", "solver")
one("G09", "interpolation that does not keep a constant", "src/multigrid.cpp", "    strong.value[diagonal] += dropped;\n", "", "solver")
one("G10", "coarse unknowns without a coupling worth one", "src/multigrid.cpp", "uncoupled = .2;", "uncoupled = 0;", "solver")
one("G11", "the solver goes on without a residual", "src/node_solver.cpp", "    if (std::sqrt(dots[2]) <= limit) break; // the residual is below its estimate\n", "", "solver")
one("G12", "a group of ranks missing from the sums of the solver", "src/node_team.cpp", "for (int group = 0; group < size_; group += group_) {", "for (int group = group_; group < size_; group += group_) {", "solver")
one("G13", "amplification from single entries of the inverse", "src/node_solver.cpp", "return sum + std::abs(v);", "return std::max(sum, std::abs(v));", "solver")
