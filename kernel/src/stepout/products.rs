use super::{W, r};
use std::fmt::Write;

/// A product in the order of the body's solids. Colour channels are red, green and blue.
#[derive(Default)]
pub struct StepPart {
    pub name: String,
    pub colour: Option<[u8; 3]>,
}

fn label(name: &str) -> String {
    let mut text = String::new();
    for c in name.chars() {
        match c {
            '\'' => text.push_str("''"),
            '\\' => text.push_str(r"\\"),
            ' '..='~' => text.push(c),
            _ => {
                let code = c as u32;
                if code <= 0xffff {
                    let _ = write!(text, "\\X2\\{code:04X}\\X0\\");
                } else {
                    let _ = write!(text, "\\X4\\{code:08X}\\X0\\");
                }
            }
        }
    }
    text
}

impl W {
    pub(super) fn product(&mut self, pc: usize, ac: usize, id: &str, name: &str) -> usize {
        let pr = self.ent(&format!("PRODUCT('{}','{}','',(#{pc}))", label(id), label(name)));
        let pdf = self.ent(&format!("PRODUCT_DEFINITION_FORMATION('','',#{pr})"));
        let pdc = self.ent(&format!(
            "PRODUCT_DEFINITION_CONTEXT('part definition',#{ac},'design')"
        ));
        let pd = self.ent(&format!("PRODUCT_DEFINITION('design','',#{pdf},#{pdc})"));
        self.ent(&format!("PRODUCT_DEFINITION_SHAPE('','',#{pd})"))
    }

    pub(super) fn representation(&mut self, pds: usize, items: &[usize], ctx: usize) {
        let rep = self.ent(&format!(
            "ADVANCED_BREP_SHAPE_REPRESENTATION('',({}),#{ctx})",
            Self::list(items)
        ));
        self.ent(&format!("SHAPE_DEFINITION_REPRESENTATION(#{pds},#{rep})"));
    }

    pub(super) fn style(&mut self, solid: usize, colour: [u8; 3]) -> usize {
        let [red, green, blue] = colour.map(|c| r(f64::from(c) / 255.));
        let rgb = self.ent(&format!("COLOUR_RGB('',{red},{green},{blue})"));
        let fill = self.ent(&format!("FILL_AREA_STYLE_COLOUR('',#{rgb})"));
        let area = self.ent(&format!("FILL_AREA_STYLE('',(#{fill}))"));
        let surface = self.ent(&format!("SURFACE_STYLE_FILL_AREA(#{area})"));
        let side = self.ent(&format!("SURFACE_SIDE_STYLE('',(#{surface}))"));
        let style = self.ent(&format!("SURFACE_STYLE_USAGE(.BOTH.,#{side})"));
        let assignment = self.ent(&format!("PRESENTATION_STYLE_ASSIGNMENT((#{style}))"));
        self.ent(&format!("STYLED_ITEM('',(#{assignment}),#{solid})"))
    }
}
