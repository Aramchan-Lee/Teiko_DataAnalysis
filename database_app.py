import streamlit as st
import pandas as pd
import sqlite3
import plotly.express as px
import plotly.graph_objects as go

st.set_page_config(page_title="Clinical Trial Dashboard", layout="wide")

st.title("Clinical Trial Analysis Dashboard")
st.markdown("---")

# Load data
@st.cache_data
def load_data():
    conn = sqlite3.connect('ClinicalTrial_Part1.db')
    
    query = """
    SELECT 
        s.sample_id,
        s.indication,
        s.treatment,
        s.time_from_treatment_start,
        s.response,
        s.gender,
        s.project,
        c.population,
        c.count,
        ROUND(100.0 * c.count / SUM(c.count) OVER (PARTITION BY s.sample_id), 2) as percentage
    FROM samples s
    JOIN cell_counts c ON s.sample_id = c.sample_id
    """
    
    df = pd.read_sql_query(query, conn)
    conn.close()
    return df

try:
    df = load_data()
except:
    st.error("Database not found. Please run Main_Analysis_Pipeline.py first to generate ClinicalTrial_Part1.db")
    st.stop()

# Sidebar filters
st.sidebar.header("Filters")

indications = st.sidebar.multiselect(
    "Indication",
    options=df['indication'].unique(),
    default=df['indication'].unique()
)

treatments = st.sidebar.multiselect(
    "Treatment",
    options=df['treatment'].unique(),
    default=df['treatment'].unique()
)

filtered_df = df[
    (df['indication'].isin(indications)) &
    (df['treatment'].isin(treatments))
]

# Tabs
tab1, tab2, tab3 = st.tabs(["Overview", "Statistical Analysis", "Data Table"])

with tab1:
    st.header("Data Overview")
    
    col1, col2, col3 = st.columns(3)
    
    with col1:
        st.metric("Total Samples", filtered_df['sample_id'].nunique())
    
    with col2:
        st.metric("Indications", filtered_df['indication'].nunique())
    
    with col3:
        st.metric("Treatments", filtered_df['treatment'].nunique())
    
    st.subheader("Cell Population Distribution")
    
    avg_pct = filtered_df.groupby('population')['percentage'].mean().reset_index()
    avg_pct.columns = ['Population', 'Average Percentage']
    
    fig = px.bar(avg_pct, x='Population', y='Average Percentage', 
                 title='Average Cell Population Percentages',
                 color='Average Percentage',
                 color_continuous_scale='Blues')
    fig.update_layout(xaxis_tickangle=-45)
    st.plotly_chart(fig, use_container_width=True)

with tab2:
    st.header("Statistical Analysis: Responders vs Non-Responders")
    
    # Load statistical results
    try:
        stats_df = pd.read_csv('StatisticalResults_Part3.csv')
        st.dataframe(stats_df, use_container_width=True)
        
        st.subheader("Cell Population Comparisons")
        
        melanoma_df = df[
            (df['indication'] == 'melanoma') &
            (df['treatment'] == 'miraclib')
        ]
        
        populations = melanoma_df['population'].unique()
        
        for pop in populations:
            pop_data = melanoma_df[melanoma_df['population'] == pop]
            
            fig = go.Figure()
            
            for response in ['yes', 'no']:
                data = pop_data[pop_data['response'] == response]['percentage']
                fig.add_trace(go.Box(
                    y=data,
                    name='Responder' if response == 'yes' else 'Non-Responder',
                    boxmean='sd'
                ))
            
            fig.update_layout(
                title=f'{pop.replace("_", " ").title()} Distribution',
                yaxis_title='Percentage (%)',
                showlegend=True
            )
            
            st.plotly_chart(fig, use_container_width=True)
    except FileNotFoundError:
        st.warning("Statistical results not found. Run Main_Analysis_Pipeline.py first.")

with tab3:
    st.header("Frequency Table")
    
    display_df = filtered_df[['sample_id', 'indication', 'treatment', 'response', 
                               'population', 'count', 'percentage']].copy()
    display_df.columns = ['Sample', 'Indication', 'Treatment', 'Response', 
                          'Population', 'Count', 'Percentage']
    
    st.dataframe(display_df, use_container_width=True, height=600)
    
    csv = display_df.to_csv(index=False)
    st.download_button(
        label="Download Data as CSV",
        data=csv,
        file_name="frequency_table.csv",
        mime="text/csv"
    )

st.sidebar.markdown("---")
st.sidebar.markdown("### About")
st.sidebar.info("Interactive dashboard for clinical trial immune cell population data analysis.")
